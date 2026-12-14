#!/usr/bin/env python
import argparse
import csv
import pandas as pd
import numpy as np
from scipy.stats import rankdata
from sklearn.decomposition import PCA
from importlib.resources import files
from pathlib import Path
from joblib import Parallel, delayed
from threadpoolctl import threadpool_limits

try:
    from tqdm.auto import tqdm
except Exception:
    # fallback: if tqdm is not installed, tqdm(...) just returns the iterable unchanged
    def tqdm(x, **kwargs):
        return x

# Supported methods
signature_score_calculation_methods = {
    "pca": "pca",
    "zscore": "zscore",
    "ssgsea": "ssgsea",
    "integration": "integration"
}

# Debug flag
default_debug = False

def _merge_signature_groups(all_sigs, signature_names):
    """
    Merge multiple top-level signature GROUP dicts (name->genes) into one dict.
    - signature_names: list of group names, may contain comma-separated tokens
    - supports special token 'all' (case-insensitive) to use all dict-valued groups
    - if a signature name collides with different gene sets, rename to '<name>__<group>'
    """
    expanded = []
    for tok in signature_names:
        expanded.extend([t.strip() for t in str(tok).split(',') if t.strip()])

    if any(t.lower() == 'all' for t in expanded):
        selected_groups = [k for k, v in all_sigs.items() if isinstance(v, dict)]
    else:
        selected_groups = expanded

    if default_debug:
        print(f"DEBUG: Selected groups -> {selected_groups}")

    combined = {}
    for grp in selected_groups:
        sig_dict = all_sigs.get(grp)
        if not isinstance(sig_dict, dict):
            raise KeyError(f"Signature group '{grp}' must map to dict(name->genes) in the pickle.")
        for sig_name, genes in sig_dict.items():
            if isinstance(genes, str):
                genes = [genes]
            if sig_name in combined:
                if set(combined[sig_name]) == set(genes):
                    continue
                new_name = f"{sig_name}__{grp}"
                if default_debug:
                    print(f"DEBUG: name collision on '{sig_name}', renamed to '{new_name}'")
                combined[new_name] = list(genes)
            else:
                combined[sig_name] = list(genes)
    if default_debug:
        print(f"DEBUG: Combined signatures: {len(combined)}")
    return combined

def load_signatures(pkl_path):
    """Load signature collections from a pickle file."""
    return pd.read_pickle(pkl_path)

def read_score_matrix(path):
    """Preserve adjacent expression values and ties when parsing decimal text."""
    suffixes = [s.lower() for s in Path(path).suffixes]
    if suffixes and suffixes[-1] in {'.gz', '.bz2', '.xz', '.zip', '.zst'}:
        suffixes.pop()
    formats = {'.csv': ',', '.tsv': '\t', '.txt': '\t'}
    if suffixes and suffixes[-1] in formats:
        return pd.read_csv(path, sep=formats[suffixes[-1]], index_col=0, float_precision='round_trip')
    with pd.io.common.get_handle(path, 'r', compression='infer') as handles:
        stream = handles.handle
        delimiter = csv.Sniffer().sniff(stream.readline(), delimiters=',\t;| ').delimiter
        stream.seek(0)
        return pd.read_csv(stream, sep=delimiter, index_col=0, float_precision='round_trip')

def _log2eset_like(eset: pd.DataFrame) -> pd.DataFrame:
    """Emulate R's log2eset heuristic (only log when distribution suggests it)."""
    q = np.nanquantile(eset.values, [0.0, 0.25, 0.5, 0.75, 0.99, 1.0])
    log_judge = (
        (q[4] > 100)
        or (q[5] - q[0] > 50 and q[1] > 0)
        or (q[1] > 0 and q[1] < 1 and q[3] > 1 and q[3] < 2)
    )
    if log_judge:
        eset = eset.copy()
        eset[eset < 0] = 0
        eset = np.log2(eset + 1)
    return eset


def _feature_manipulation_like(eset: pd.DataFrame) -> pd.DataFrame:
    """Filter genes with NA/Inf/non‑numeric/zero‑sd like R's feature_manipulation."""
    eset = eset.copy()
    numeric_cols = [c for c in eset.columns if np.issubdtype(eset[c].dtype, np.number)]
    eset = eset[numeric_cols]

    finite = np.isfinite(eset).all(axis=1)
    eset = eset.loc[finite]

    sd = eset.std(axis=1, ddof=1)
    eset = eset.loc[sd > 0]
    return eset


def preprocess_eset(eset, adjust_eset):
    """Log2-transform conditionally and optionally drop problematic genes."""
    if default_debug:
        print(f"DEBUG: Preprocess: shape={eset.shape}, adjust={adjust_eset}")
    eset_proc = eset.copy()
    if eset_proc.shape[1] < 5000:
        eset_proc = _log2eset_like(eset_proc)
    if adjust_eset:
        eset_proc = _feature_manipulation_like(eset_proc)
    if default_debug:
        print(f"DEBUG: After preprocess: shape={eset_proc.shape}")
    return eset_proc

def filter_signatures(sig_dict, eset, min_genes):
    """Keep only signatures with at least min_genes present in eset."""
    out = {}
    for name, genes in sig_dict.items():
        present = [g for g in dict.fromkeys(genes) if g in eset.index]
        if default_debug:
            print(f"DEBUG: {name}: {len(present)} genes in eset")
        if len(present) >= min_genes:
            out[name] = present
    if default_debug:
        print(f"DEBUG: {len(out)} signatures retained (min_genes={min_genes})")
    return out

def sig_score_pca(eset, sig_dict, mini_gene_count, adjust_eset, parallel_size=1):
    """
    Parallel PCA implementation: one PCA (PC1) per signature.
    Preserves original semantics (center+scale per gene, PCA(1), flip by corr with mean expression).
    """
    eset2 = preprocess_eset(eset, adjust_eset)

    min_size = max(mini_gene_count, 2)
    sigs = filter_signatures(sig_dict, eset2, min_size)

    items = list(sigs.items())

    def _one(name, genes):
        tmp = eset2.loc[genes]
        mat = tmp.T                          # samples × genes
        # z-score by gene
        mat = mat.sub(mat.mean(axis=0), axis=1)
        mat = mat.div(mat.std(axis=0, ddof=1).replace(0, np.nan), axis=1).fillna(0.0)

        pca = PCA(n_components=1, svd_solver='full', random_state=0)
        pc1 = pca.fit_transform(mat.values)[:, 0]   # length = n_samples

        # IOBR orients PC1 by Pearson correlation with the unscaled gene mean.
        # When the mean is constant R returns NA; the SVD sign is arbitrary.
        mean_expr = tmp.mean(axis=0).to_numpy()
        if np.ptp(mean_expr) == 0 or np.ptp(pc1) == 0:
            return name, np.full(len(pc1), np.nan)
        return name, pc1 * np.sign(np.corrcoef(pc1, mean_expr)[0, 1])

    if parallel_size and parallel_size > 1:
        with threadpool_limits(limits=1, user_api='blas'):
            results = Parallel(n_jobs=int(parallel_size), prefer="threads")(
                delayed(_one)(name, genes) for name, genes in tqdm(items, desc="PCA signatures", unit="sig")
            )
    else:
        results = [ _one(name, genes) for name, genes in tqdm(items, desc="PCA signatures", unit="sig") ]

    pdata = pd.DataFrame(dict(results), index=eset.columns.rename('ID')).reset_index()
    # TME contrasts (unchanged)
    if {'TMEscoreA_CIR','TMEscoreB_CIR'}.issubset(sigs):
        pdata['TMEscore_CIR'] = pdata['TMEscoreA_CIR'] - pdata['TMEscoreB_CIR']
    if {'TMEscoreA_plus','TMEscoreB_plus'}.issubset(sigs):
        pdata['TMEscore_plus'] = pdata['TMEscoreA_plus'] - pdata['TMEscoreB_plus']

    return pdata

def sig_score_zscore(eset, sig_dict, mini_gene_count, adjust_eset, parallel_size=1):
    """
    Parallel zscore implementation: for each signature take mean across genes (colMeans).
    Preserves original semantics.
    """
    pdata = pd.DataFrame({'ID': eset.columns})
    eset2 = preprocess_eset(eset, adjust_eset)

    min_size = max(mini_gene_count, 2)
    sigs = filter_signatures(sig_dict, eset2, min_size)

    items = list(sigs.items())

    def _one(name, genes):
        valid = sorted(set(genes) & set(eset2.index))
        if len(valid) == 0:
            return name, np.zeros(len(eset2.columns), dtype=float)
        mat = eset2.loc[valid]               # genes × samples
        return name, mat.mean(axis=0).values

    if parallel_size and parallel_size > 1:
        results = Parallel(n_jobs=int(parallel_size), prefer="processes")(
            delayed(_one)(name, genes) for name, genes in tqdm(items, desc="zscore signatures", unit="sig")
        )
    else:
        results = [ _one(name, genes) for name, genes in tqdm(items, desc="zscore signatures", unit="sig") ]

    for name, vec in results:
        pdata[name] = vec

    # TME contrasts (unchanged)
    if {'TMEscoreA_CIR','TMEscoreB_CIR'}.issubset(sigs):
        pdata['TMEscore_CIR'] = pdata['TMEscoreA_CIR'] - pdata['TMEscoreB_CIR']
    if {'TMEscoreA_plus','TMEscoreB_plus'}.issubset(sigs):
        pdata['TMEscore_plus'] = pdata['TMEscoreA_plus'] - pdata['TMEscoreB_plus']

    return pdata

def sig_score_ssgsea(eset, sig_dict, mini_gene_count, adjust_eset, parallel_size):
    expression = preprocess_eset(eset, adjust_eset)
    if expression.index.has_duplicates:
        expression = expression.groupby(level=0, sort=False).mean()
    sigs = filter_signatures(sig_dict, expression, max(mini_gene_count, 5))
    samples = expression.columns.rename('ID')
    if not sigs:
        return pd.DataFrame({'ID': samples})

    n_genes = len(expression)
    sizes = np.array([len(genes) for genes in sigs.values()])
    if np.any(sizes == n_genes):
        raise ValueError("ssGSEA requires at least one background gene outside each signature.")
    offsets = np.r_[0, np.cumsum(sizes[:-1])]
    members = expression.index.get_indexer([gene for genes in sigs.values() for gene in genes])
    values = expression.to_numpy(dtype=float)
    descending = np.arange(n_genes, 0, -1)
    total_positions = n_genes * (n_genes + 1) / 2

    def score_sample(column):
        # GSVA truncates average ranks to integers and resolves ties in input
        # gene order. Each position is the number of walk steps it contributes.
        sample = values[:, column]
        present = ~np.isnan(sample)
        ranks = np.full(n_genes, np.nan)
        ranks[present] = np.floor(rankdata(sample[present], method='average'))
        order = np.argsort(-ranks, kind='stable')
        positions = np.empty(n_genes, dtype=np.intp)
        positions[order] = descending
        hits = positions[members]
        weights = ranks[members] ** 0.25
        weighted_hits = np.add.reduceat(hits * weights, offsets) / np.add.reduceat(weights, offsets)
        misses = (total_positions - np.add.reduceat(hits, offsets)) / (n_genes - sizes)
        return weighted_hits - misses

    scores = np.asarray(Parallel(n_jobs=max(1, parallel_size or 1), prefer='threads')(
        delayed(score_sample)(j) for j in range(len(samples))))
    # One range across all signatures and samples, before the TME contrasts.
    if not np.isfinite(scores).any():
        raise ValueError("Cannot normalize ssGSEA scores without any finite enrichment scores.")
    with np.errstate(divide='ignore', invalid='ignore'):
        scores /= np.nanmax(scores) - np.nanmin(scores)
    result = pd.DataFrame(scores, index=samples, columns=list(sigs))
    for suffix in ('CIR', 'plus'):
        a, b = f'TMEscoreA_{suffix}', f'TMEscoreB_{suffix}'
        if a in result and b in result:
            result[f'TMEscore_{suffix}'] = result[a] - result[b]
    return result.sort_index().reset_index()


def sig_score_integration(eset, sig_dict, mini_gene_count, adjust_eset, parallel_size):
    p = sig_score_pca(eset, sig_dict, mini_gene_count, adjust_eset, parallel_size)
    z = sig_score_zscore(eset, sig_dict, mini_gene_count, adjust_eset)
    s = sig_score_ssgsea(eset, sig_dict, mini_gene_count, adjust_eset, parallel_size)
    return pd.concat([p.set_index('ID').add_suffix('_PCA'),
                      z.set_index('ID').add_suffix('_zscore'),
                      s.set_index('ID').add_suffix('_ssGSEA')], axis=1).reset_index()


def calculate_sig_score(eset, signature_names, method, mini_gene_count, adjust_eset, parallel_size):
    resource_pkg = 'iobrpy.resources'
    resource_path = files(resource_pkg).joinpath('calculate_data.pkl')
    all_sigs = pd.read_pickle(resource_path)
    sig_dict = _merge_signature_groups(all_sigs, signature_names)
    if not isinstance(sig_dict, dict) or len(sig_dict) == 0:
        raise KeyError(f"No valid signatures found from groups: {signature_names}")
    m = method.lower()
    if m == 'pca': return sig_score_pca(eset, sig_dict, mini_gene_count, adjust_eset, parallel_size)
    if m == 'zscore': return sig_score_zscore(eset, sig_dict, mini_gene_count, adjust_eset, parallel_size)
    if m == 'ssgsea': return sig_score_ssgsea(eset, sig_dict, mini_gene_count, adjust_eset, parallel_size)
    if m == 'integration': return sig_score_integration(eset, sig_dict, mini_gene_count, adjust_eset, parallel_size)
    raise ValueError("Unknown method")

def main():
    p = argparse.ArgumentParser(description="Calculate signature scores (PCA, z-score, ssGSEA, integration).")
    p.add_argument(
        '-i', '--input',
        dest='input_matrix',
        required=True,
        help='Path to input expression matrix (CSV/TSV, genes×samples)'
    )
    p.add_argument(
        '--signature',
        required=True,
        nargs='+',
        help=('One or more signature GROUP names to use. '
              'Examples: signature_collection signature_tme  (space-separated), '
              'or signature_collection,signature_tme (comma-separated). '
              'Supported groups include: go_bp, go_cc, go_mf, '
              'signature_collection, signature_tme, signature_sc, signature_tumor, '
              'signature_metabolism, kegg, hallmark, reactome, or "all" to use all groups.')
    )
    p.add_argument(
        '--method',
        default='pca',
        choices=list(signature_score_calculation_methods.values()),
        help='Scoring method to apply: "pca", "zscore", "ssgsea" or "integration"'
    )
    p.add_argument(
        '--mini_gene_count',
        type=int,
        default=3,
        help='Minimum number of genes required in a signature to be scored'
    )
    p.add_argument(
        '--adjust_eset',
        action='store_true',
        help='Whether to perform additional Inf/zero‐sd filtering after log2 transform'
    )
    p.add_argument(
        '--parallel_size',
        type=int,
        default=1,
        help='Threads for scoring (PCA/zscore/ssGSEA)'
    )
    p.add_argument(
        '-o', '--output',
        dest='output_matrix',
        required=True,
        help='Path to save the resulting scores matrix'
    )
    p.add_argument(
        '--debug',
        action='store_true',
        help='Enable debug output'
    )
    args = p.parse_args()

    if args.debug:
        global default_debug
        default_debug = True
        print("DEBUG args:", vars(args))

    # load expression
    eset = read_score_matrix(args.input_matrix)
    if args.debug:
        print("DEBUG eset shape:", eset.shape)

    # calculate
    res = calculate_sig_score(eset, args.signature, args.method,
                              args.mini_gene_count, args.adjust_eset,
                              args.parallel_size)

    # final save (unchanged)
    # for ssgsea we want index (ID column); others index=False
    if args.method.lower() == 'ssgsea':
        res.to_csv(args.output_matrix, index=False)
    else:
        res.to_csv(args.output_matrix, index=False)

    print(f"Saved scores to {args.output_matrix}")

if __name__ == '__main__':
    main()
