#!/usr/bin/env python3
"""EPIC cell-fraction estimation with the constrained fit used by R EPIC."""
import argparse
import logging
import os
import pickle
import warnings
import numpy as np
import pandas as pd
from scipy.optimize import LinearConstraint, minimize
from scipy.stats import pearsonr, spearmanr
from tqdm import tqdm
from importlib.resources import files
from iobrpy.utils.print_colorful_message import print_colorful_message
from iobrpy.workflow._epic_solver import barrier_fit, fit_weighted_batch

# Cap each large solver work array at about 1 MiB, including custom panels.
_BATCH_ELEMENTS = 131_072
_MAX_BATCH = 1024

# ---------------- DEFAULT mRNA PER CELL ----------------
mRNA_cell_default = {
    'Bcells': 0.4016,
    'Macrophages': 1.4196,
    'Monocytes': 1.4196,
    'Neutrophils': 0.1300,
    'NKcells': 0.4396,
    'Tcells': 0.3952,
    'CD4_Tcells': 0.3952,
    'CD8_Tcells': 0.3952,
    'Thelper': 0.3952,
    'Treg': 0.3952,
    'otherCells': 0.4000,
    'default': 0.4000
}



# ---------------- INTERNAL UTILITIES -------------------
def infer_sep(filepath: str) -> str:
    ext = os.path.splitext(filepath)[1].lower()
    if ext == '.csv':
        return ','
    if ext in ('.tsv', '.txt'):
        return '\t'
    return None


def merge_duplicates(mat: pd.DataFrame, in_type=None) -> pd.DataFrame:
    """Merge duplicated gene rows by median (fast groupby)."""
    if mat.index.has_duplicates:
        n_dup = mat.index.duplicated().sum()
        warnings.warn(
            f"There are {n_dup} duplicated gene names"
            + (f" in the {in_type}" if in_type else "")
            + "; using median."
        )
        mat = mat.groupby(level=0, sort=False).median(numeric_only=True)
    return mat


def scale_counts(counts: pd.DataFrame,
                 sig_genes=None,
                 renorm_genes=None,
                 norm_fact=None):
    """CPM-like scaling to 1e6, returning (scaled_counts, norm_factor)."""
    counts = counts.loc[:, ~counts.columns.duplicated()]
    if sig_genes is None:
        sig_genes = counts.index.tolist()
    if norm_fact is None:
        if renorm_genes is None:
            renorm_genes = counts.index.tolist()
        # protect against zeros
        norm_fact = counts.loc[renorm_genes].sum(axis=0).replace(0, 1.0)
    sub = counts.loc[sig_genes]
    scaled = sub.div(norm_fact, axis=1) * 1e6
    return scaled, norm_fact


def _to_df(raw, meta):
    if isinstance(raw, pd.DataFrame):
        return raw
    if isinstance(raw, np.ndarray):
        r, c = raw.shape
        idx = meta.get('rownames', meta.get('row_names', meta.get('genes')))
        cols = meta.get('colnames', meta.get('col_names', meta.get('cellTypes')))
        if idx is None or cols is None:
            warnings.warn("ndarray missing metadata; using integer indices.")
            idx, cols = range(r), range(c)
        return pd.DataFrame(raw, index=idx, columns=cols)
    raise TypeError("Raw reference must be DataFrame or ndarray.")


def _parse_keyval(arg: str) -> dict:
    if not arg:
        return {}
    return {k: float(v) for k, v in (item.split('=') for item in arg.split(','))}


def _parse_sigfile(path: str) -> list:
    if os.path.isfile(path) and path.endswith('.gmt'):
        genes = []
        with open(path) as f:
            for line in f:
                parts = line.strip().split("\t")
                genes.extend(parts[2:])
        return list(dict.fromkeys(genes))
    return [g for g in path.split(',') if g]


# ---------------- CORE: EPIC ---------------------------
def EPIC(bulk: pd.DataFrame,
         reference: dict,
         mRNA_cell=None,
         mRNA_cell_sub=None,
         sig_genes=None,
         scale_exprs=True,
         with_other_cells=True,
         constrained_sum=True,
         range_based_optim=False,
         solver=None,
         init_jitter=0.0,
         unlog_bulk=False):
    # 0) optional unlog (compat: main() exposes --unlog; pass via there)
    if unlog_bulk:
        bulk = np.exp2(bulk)

    # 1) remove all-NA genes and merge duplicates
    na_all = bulk.isna().all(axis=1)
    if na_all.any():
        warnings.warn(f"{na_all.sum()} genes are NA in all bulk samples; removing.")
        bulk = bulk.loc[~na_all]
    bulk = merge_duplicates(bulk, "bulk samples")

    refP = merge_duplicates(reference['refProfiles'], "reference profiles").loc[:, ~reference['refProfiles'].columns.duplicated()]
    refV = (merge_duplicates(reference['refProfiles.var'], "reference profiles var").loc[:, refP.columns]
            if reference.get('var_present', True) and reference.get('refProfiles.var') is not None else None)

    # 2) signature genes
    common = bulk.index.intersection(refP.index)
    if sig_genes is None:
        sig = [g for g in reference['sigGenes'] if g in common]
    else:
        sig = [g for g in sig_genes if g in common]
    sig = list(dict.fromkeys(sig))
    if len(sig) < refP.shape[1]:
        raise ValueError(f"Only {len(sig)} signature genes < {refP.shape[1]} cell types.")

    # 3) scaling (CPM 1e6) — same factor set for bulk/ref to preserve ratios
    if scale_exprs:
        bulk_s, norm_bulk = scale_counts(bulk, sig, common)
        ref_s,  norm_ref  = scale_counts(refP, sig, common)
        if refV is not None:
            refV_s, _ = scale_counts(refV, sig, common, norm_ref)
        else:
            refV_s = None
    else:
        bulk_s = bulk.loc[sig]
        ref_s  = refP.loc[sig]
        refV_s = refV.loc[sig] if refV is not None else None

    # 4) mRNA per cell
    if mRNA_cell is None:
        mRNA_cell = reference.get('mRNA_cell', mRNA_cell_default).copy()
    if mRNA_cell_sub:
        mRNA_cell.update(mRNA_cell_sub)

    # 5) compute per-gene weights (as in original EPIC)
    if refV_s is not None and not range_based_optim:
        w = (ref_s.div(refV_s + 1e-12)).sum(axis=1).to_numpy()
        med_w = np.median(w[w > 0]) if np.any(w > 0) else 1.0
        w = np.minimum(w, 100.0 * med_w)
    else:
        w = np.ones(len(sig), dtype=float)

    A = ref_s.to_numpy(dtype=float)
    B = bulk_s.to_numpy(dtype=float)
    n_samples, nC = B.shape[1], A.shape[1]
    cell_types = list(ref_s.columns)
    constraints = np.eye(nC)
    bounds = np.zeros(nC)
    if constrained_sum:
        constraints = np.vstack((constraints, np.ones(nC), -np.ones(nC)))
        bounds = np.r_[bounds, 0.0 if with_other_cells else 0.99, -1.0]

    if range_based_optim:
        variation = refV_s.to_numpy(dtype=float) if refV_s is not None else 0.0
        upper, lower = A + variation, A - variation

    mprops = np.empty((n_samples, nC))
    gof_list = []
    initial = np.full(nC, (1 - 1e-5) / nC)
    # Amortize NumPy dispatch across samples without spawning worker threads.
    # Keep randomized starts, range fits and small inputs on the scalar path.
    batch_size = min(_MAX_BATCH, _BATCH_ELEMENTS // max(len(sig), (nC + 1) * nC))
    codes = None
    if not range_based_optim and init_jitter == 0 and min(batch_size, n_samples) >= 16:
        codes = np.empty(n_samples, dtype=int)
        with tqdm(total=n_samples, desc="EPIC deconvolution", unit="sample", leave=False) as progress:
            for first in range(0, n_samples, batch_size):
                block = slice(first, first + batch_size)
                mixtures = B[:, block].T
                starts = np.broadcast_to(initial, (len(mixtures), nC))
                mprops[block], codes[block] = fit_weighted_batch(
                    A, mixtures, w, starts, constraints, bounds
                )
                progress.update(len(mixtures))

    for i in tqdm(range(n_samples), desc="EPIC deconvolution", unit="sample",
                  leave=False, disable=codes is not None):
        b = B[:, i]

        if range_based_optim:
            def objective(x):
                above = lower @ x - b
                below = b - upper @ x
                return np.nansum(np.maximum(0, np.maximum(above, below)))
        else:
            def objective(x):
                residual = A @ x - b
                return np.nansum(w * np.square(residual))

        start = initial
        if init_jitter > 0:
            start = initial * np.exp(np.clip(init_jitter * (np.random.rand(nC) - 0.5), -30, 30))
            start *= (1 - 1e-5) / start.sum()

        if range_based_optim and solver in ('SLSQP', 'trust-constr'):
            result = minimize(objective, start, method=solver,
                              constraints=[LinearConstraint(constraints, bounds, np.inf)],
                              options={'maxiter': 200})
            x = result.x
            status = 0 if result.success else (result.status or 1)
            message = str(result.message)
        else:
            if codes is None:
                x, status = barrier_fit(objective, start, constraints, bounds)
            else:
                x, status = mprops[i], int(codes[i])
            message = {7: "Barrier iteration limit reached",
                       11: "Objective increased during barrier iteration"}.get(status, "")
        if not with_other_cells:
            x = x / x.sum()
        mprops[i] = x

        # Evaluate the fitted proportions after the optional normalization.
        b_est = A.dot(x)
        sp = spearmanr(b, b_est)
        pe = pearsonr(b, b_est)
        try:
            a, b0 = np.polyfit(b, b_est, 1)
        except np.linalg.LinAlgError:
            a, b0 = np.nan, np.nan
        a0 = (np.sum(b * b_est) / np.sum(b * b)) if np.sum(b * b) else np.nan
        rmse = np.sqrt(objective(x) / len(sig))
        rmse0 = np.sqrt(objective(np.zeros(nC)) / len(sig))

        gof_list.append({
            'convergeCode': status,
            'convergeMessage': message,
            'RMSE_weighted': rmse,
            'Root_mean_squared_geneExpr_weighted': rmse0,
            'spearmanR': sp.correlation, 'spearmanP': sp.pvalue,
            'pearsonR': pe.statistic, 'pearsonP': pe.pvalue,
            'regline_a_x': a,
            'regline_b': b0,
            'regline_a_x_through0': a0,
            'sum_mRNAProportions': np.sum(x)
        })

    mRNA_df = pd.DataFrame(mprops, index=bulk_s.columns, columns=cell_types)
    if with_other_cells:
        mRNA_df['otherCells'] = 1 - mRNA_df.sum(axis=1)
    # Convert mRNA to cell fractions using per-cell mRNA content
    denom = [mRNA_cell.get(c, mRNA_cell.get('default', 1.0)) for c in mRNA_df.columns]
    cf_raw = mRNA_df.div(denom, axis=1)
    cf = cf_raw.div(cf_raw.sum(axis=1), axis=0)

    gof_df = pd.DataFrame(gof_list, index=bulk_s.columns)
    unfinished = gof_df.index[gof_df['convergeCode'] != 0]
    if len(unfinished):
        examples = ', '.join(map(str, unfinished[:5]))
        logging.getLogger(__name__).warning(
            "EPIC optimization did not fully converge for %d of %d samples (including %s).",
            len(unfinished), n_samples, examples)
    return {'mRNAProportions': mRNA_df, 'cellFractions': cf, 'fit_gof': gof_df}


# ---------------- MAIN & I/O ----------------
def main():
    p = argparse.ArgumentParser(description="EPIC: deconvolute bulk expression like R EPIC().")
    p.add_argument('-i', '--input', required=True,
                   help="Path to the bulk expression matrix CSV/TSV (genes as rows, samples as columns)")
    p.add_argument('--reference', choices=['TRef','BRef','both'], default='TRef',
                   help="Reference dataset to use for deconvolution: TRef, BRef, or both")
    p.add_argument('--mRNA_cell_sub', default=None,
                   help="Optional mRNA per cell substitutions as comma-separated key=value pairs (e.g. 'Tcells=0.5,Monocytes=1.2')")
    p.add_argument('--sigGenes', default=None,
                   help="Comma-separated list of signature genes or path to a GMT file for signatures")
    p.add_argument('--no-scaleExprs', dest='scale_exprs', action='store_false',
                   help="Skip CPM scaling of expression values (use raw counts)")
    p.add_argument('--withoutOtherCells', dest='with_other_cells', action='store_false',
                   help="Exclude an 'otherCells' component in the output cell fractions")
    p.add_argument('--no-constrainedSum', dest='constrained_sum', action='store_false',
                   help="Remove the constraint that the sum of proportions ≤ 1")
    p.add_argument('--rangeBasedOptim', dest='range_based_optim', action='store_true',
                   help="Use range-based optimization accounting for reference variance bounds")
    p.add_argument('--unlog', action='store_true', default=False,
                   help="Treat bulk input as log2(expr) values and convert back via 2**x")
    p.add_argument('--solver', choices=['SLSQP','trust-constr'], default=None,
                   help="Optional alternative solver for range-based optimization (default: R EPIC fit)")
    p.add_argument('--jitter', type=float, default=0.0,
                   help="Relative jitter magnitude for initial proportion estimates (e.g. 1e-6)")
    p.add_argument('--seed', type=int, default=None,
                   help="Random seed for reproducible jitter initialization")
    p.add_argument('-o', '--output', dest='out_file', required=True,
                   help="Path to output file for cellFractions (csv/tsv/txt)")
    args = p.parse_args()

    if args.seed is not None:
        np.random.seed(args.seed)

    sep_in = infer_sep(args.input)
    bulk = pd.read_csv(args.input, sep=sep_in, index_col=0)

    # Load reference package (TRef/BRef) from iobrpy resources
    ref_pkg = files('iobrpy').joinpath('resources', 'epic_TRef_BRef.pkl')
    with ref_pkg.open('rb') as f:
        ref_data = pickle.load(f)

    # Compose the reference set(s)
    refs = []
    if args.reference in ('TRef','both'): refs.append('TRef')
    if args.reference in ('BRef','both'): refs.append('BRef')

    profs, vars_, sgs = [], [], []
    for key in refs:
        dd = ref_data[key]
        profs.append(_to_df(dd['refProfiles'], dd))
        varr = dd.get('refProfiles.var')
        vars_.append(_to_df(varr, dd) if varr is not None else None)
        sgs.extend(dd.get('sigGenes', []))

    ref_profiles = pd.concat(profs, axis=1, join='inner')
    ref_profiles = merge_duplicates(ref_profiles, "reference profiles").loc[:, ~ref_profiles.columns.duplicated()]
    ref_vars = None
    if any(v is not None for v in vars_):
        aligned = [v if v is not None else prof * 0 for v, prof in zip(vars_, profs)]
        combined = pd.concat(aligned, axis=1, join='inner')
        ref_vars = combined.loc[:, ~combined.columns.duplicated()]

    sig_ref = [g for g in dict.fromkeys(sgs) if g in ref_profiles.index]
    reference = {
        'refProfiles': ref_profiles,
        'refProfiles.var': ref_vars,
        'sigGenes': sig_ref,
        'mRNA_cell': mRNA_cell_default
    }

    # Heuristic: if no overlap, likely genes are in columns → transpose
    if not set(bulk.index).intersection(sig_ref):
        warnings.warn("Detected genes in columns; transposing bulk.")
        bulk = bulk.T

    mRNA_sub = _parse_keyval(args.mRNA_cell_sub) if args.mRNA_cell_sub else {}
    sig_file = _parse_sigfile(args.sigGenes) if args.sigGenes else None

    res = EPIC(
        bulk, reference,
        mRNA_cell=None,
        mRNA_cell_sub=mRNA_sub,
        sig_genes=sig_file,
        scale_exprs=args.scale_exprs,
        with_other_cells=args.with_other_cells,
        constrained_sum=args.constrained_sum,
        range_based_optim=args.range_based_optim,
        solver=args.solver,
        init_jitter=args.jitter,
        unlog_bulk=args.unlog
    )

    # Save cell fractions
    ext = os.path.splitext(args.out_file)[1].lower()
    sep_out = ',' if ext == '.csv' else '\t'
    out_df = res['cellFractions'].copy()
    out_df.columns = [f"{col}_EPIC" for col in out_df.columns]
    out_df.to_csv(args.out_file, sep=sep_out, index=True)

    print(f"Saved cellFractions to {args.out_file}")
    print("   ")
    print_colorful_message("#########################################################", "blue")
    print_colorful_message(" IOBRpy: Immuno-Oncology Biological Research using Python ", "cyan")
    print_colorful_message(" If you encounter any issues, please report them at ", "cyan")
    print_colorful_message(" https://github.com/IOBR/IOBRpy/issues ", "cyan")
    print_colorful_message("#########################################################", "blue")
    print(" Author: Haonan Huang, Dongqiang Zeng")
    print(" Email: interlaken@smu.edu.cn ")
    print_colorful_message("#########################################################", "blue")
    print("   ")

if __name__ == '__main__':
    main()
