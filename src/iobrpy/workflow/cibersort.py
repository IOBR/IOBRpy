import numpy as np
import pandas as pd
from sklearn.svm import NuSVR
from importlib.resources import files
from joblib import Parallel, delayed
import joblib
import argparse
import csv
from decimal import Decimal, localcontext
from math import sqrt
from pandas.io.common import get_handle
from scipy.stats import rankdata

# -------- progress bar (tqdm) with robust fallbacks (Py3.9+) --------
# We prefer tqdm.auto.tqdm; if tqdm.contrib.tqdm_joblib is missing, we provide a
# small compatible shim that works with joblib's BatchCompletionCallBack.
try:
    from tqdm.auto import tqdm  # UI-friendly tqdm
except Exception:
    # Minimal no-op fallback if tqdm is not installed
    class _NoTqdm:
        def __init__(self, *a, **k): pass
        def update(self, *a, **k): pass
        def close(self): pass
        def __enter__(self): return self
        def __exit__(self, exc_type, exc, tb): return False
    def tqdm(*a, **k): return _NoTqdm()

# Try official contrib first; if unavailable, use a local shim.
try:
    from tqdm.contrib import tqdm_joblib  # may be missing on older tqdm
except Exception:
    class tqdm_joblib:
        """
        A lightweight drop-in replacement of tqdm.contrib.tqdm_joblib.
        It updates `tqdm_bar` every time a joblib batch completes.
        """
        def __init__(self, tqdm_bar):
            self.tqdm_bar = tqdm_bar
            self._orig = None

        def __enter__(self):
            # Save original callback
            self._orig = joblib.parallel.BatchCompletionCallBack
            tqdm_bar = self.tqdm_bar

            class TqdmBatchCompletionCallback(self._orig):
                def __call__(self, *args, **kwargs):
                    try:
                        tqdm_bar.update(n=self.batch_size)
                    finally:
                        return super().__call__(*args, **kwargs)

            joblib.parallel.BatchCompletionCallBack = TqdmBatchCompletionCallback
            return self

        def __exit__(self, exc_type, exc, tb):
            # Restore and close the bar
            joblib.parallel.BatchCompletionCallBack = self._orig
            self.tqdm_bar.close()
            return False

# -------------------- small, fast utilities --------------------
def zscore1d(a: np.ndarray) -> np.ndarray:
    """
    Safe 1D z-score using sample variance (ddof=1).
    Returns zeros if variance is zero or array length is <2.
    """
    a = a.astype(np.float64, copy=False)
    if a.size < 2:
        return np.zeros_like(a, dtype=np.float64)
    # R accumulates mean and variance in extended precision. numpy.longdouble
    # is only float64 on Windows. This step only sees the shared LM22 genes.
    with localcontext() as ctx:
        ctx.prec = 40
        values = [Decimal.from_float(v) for v in a.flat]
        mean = sum(values) / a.size
        variance = sum((v - mean) ** 2 for v in values) / (a.size - 1)
    sd = sqrt(float(variance))
    if sd == 0.0:
        return np.zeros_like(a, dtype=np.float64)
    return (a - float(mean)) / sd

def corr_pearson_fast(a: np.ndarray, b: np.ndarray) -> float:
    """
    Fast Pearson correlation for float arrays using a single dot product.
    """
    a = a.astype(np.float64, copy=False)
    b = b.astype(np.float64, copy=False)
    am = a.mean(dtype=np.float64)
    bm = b.mean(dtype=np.float64)
    av = a - am
    bv = b - bm
    denom = np.sqrt((av * av).sum(dtype=np.float64) * (bv * bv).sum(dtype=np.float64))
    if denom == 0.0:
        return 0.0
    return float((av * bv).sum(dtype=np.float64) / denom)

def quantile_normalize_fast(Y: np.ndarray) -> np.ndarray:
    """
    Standard quantile normalization (columns = samples).
    Input: G x N (genes x samples). Output has the same shape.
    """
    target = np.sort(Y, axis=0).mean(axis=1)
    ranks = np.arange(1, len(target) + 1)
    out = np.empty_like(Y, dtype=np.float64)
    for j, values in enumerate(Y.T):
        # preprocessCore interpolates at the middle rank of a tie.
        out[:, j] = np.interp(rankdata(values, method="average"), ranks, target)
    return out

def make_unique(index):
    """
    Make index labels unique by appending .2, .3, ... for duplicates.
    """
    counts = {}
    out = []
    for name in index:
        c = counts.get(name, 0) + 1
        counts[name] = c
        out.append(name if c == 1 else f"{name}.{c}")
    return out

# -------------------- core CIBERSORT solver --------------------
def _linear_kernel(X):
    # e1071's LIBSVM accumulates dot products in feature order. BLAS can
    # round them differently, changing the SVR solution on LM22.
    kernel = np.zeros((len(X), len(X)), dtype=np.float64)
    for column in X.T:
        kernel += np.outer(column, column)
    return kernel


def core_alg(X: np.ndarray, y: np.ndarray, absolute=False, abs_method='sig.score', kernel=None):
    """
    Solve cell-type weights for a single sample using linear NuSVR with
    three nu values; pick the first model with minimum RMSE.
    X: G x C (genes x cell types), standardized.
    y: G (z-scored mixture).
    Returns dict with weights, RMSE, and correlation.
    """
    nu_values = (0.25, 0.5, 0.75)
    best = None
    best_rmse = np.inf
    if kernel is None:
        kernel = _linear_kernel(X)

    for nu_val in nu_values:
        model = NuSVR(kernel='precomputed', nu=nu_val)
        model.fit(kernel, y)
        w = model.dual_coef_[0] @ X[model.support_]
        w[w < 0] = 0.0                        # clamp negatives

        s = w.sum()
        if s <= 0:
            # fallback to uniform weights to avoid NaNs
            w_use = np.full_like(w, 1.0 / max(len(w), 1))
            w_raw = w_use
            s = float(w_raw.sum())
        else:
            w_use = w / s
            w_raw = w

        # Reconstruct the mixture and evaluate fit
        k = X @ w_use                          # G
        rmse = float(np.sqrt(np.mean((k - y) ** 2)))
        r = corr_pearson_fast(k, y)

        if rmse < best_rmse:
            best_rmse = rmse
            best = (w_use, w_raw, s, rmse, r)

    return {
        "w": best[0],
        "w_raw": best[1],
        "w_raw_sum": best[2],
        "mix_rmse": best[3],
        "mix_r": best[4],
    }

# -------------------- permutation helpers --------------------
def _r_uniform_words(seed: int):
    """High 16 bits of successive R Mersenne-Twister uniforms."""
    # set.seed() warms up the LCG 50 times, then overwrites the first
    # generated word with the MT position. The remaining 624 seed the state.
    state = int(seed)
    key = np.empty(624, dtype=np.uint32)
    for i in range(51 + len(key)):
        state = (69069 * state + 1) & 0xFFFFFFFF
        if i >= 51:
            key[i - 51] = state
    mt = np.random.MT19937(0)
    mt.state = {"bit_generator": "MT19937", "state": {"key": key, "pos": len(key)}}
    while True:
        yield from (mt.random_raw(4096) >> 16).tolist()


def _r_sample_indices(population: int, size: int, words) -> np.ndarray:
    """Zero-based R sample.int(population, size) with the R >= 3.6 rejection sampler."""
    if not 0 <= size <= population:
        raise ValueError("Cannot sample more positions than the population without replacement.")

    def draw(limit):
        bits = (limit - 1).bit_length()
        mask = (1 << bits) - 1
        while True:
            value = next(words)
            for _ in range(bits // 16):
                value = (value << 16) | next(words)
            value &= mask
            if value < limit:
                return value

    indices = np.empty(size, dtype=np.intp)
    if population > 10_000_000 and size <= population // 2:
        # R uses sample2 for sparse draws from very large populations.
        seen = set()
        for i in range(size):
            j = draw(population)
            while j in seen:
                j = draw(population)
            seen.add(j)
            indices[i] = j
    else:
        # Sparse partial shuffle, equivalent to swapping with the last entry.
        swaps = {}
        for i in range(size):
            remaining = population - i
            j = draw(remaining)
            indices[i] = swaps.get(j, j)
            swaps[j] = swaps.get(remaining - 1, remaining - 1)
    return indices


def _one_perm_mixr(X: np.ndarray, Y_flat: np.ndarray, absolute: bool, abs_method: str,
                   indices: np.ndarray, kernel):
    yr = zscore1d(Y_flat[indices])
    return core_alg(X, yr, absolute, abs_method, kernel)["mix_r"]


def do_perm(perm: int, X: np.ndarray, Y: np.ndarray, absolute: bool, abs_method: str,
            n_jobs: int, kernel=None, seed: int = 123):
    """Generate IOBR's null correlations from one ordered stream of draws."""
    if perm <= 0:
        return None
    Y_flat = Y.ravel(order="F")
    if kernel is None:
        kernel = _linear_kernel(X)

    # Draw in submission order so scheduling cannot change the null distribution.
    words = _r_uniform_words(seed)
    draws = (_r_sample_indices(Y_flat.size, X.shape[0], words) for _ in range(perm))
    with tqdm_joblib(tqdm(total=perm, desc="Permutations", unit="perm",
                          dynamic_ncols=True, mininterval=0.2)):
        mixr_dist = Parallel(n_jobs=max(1, int(n_jobs)), prefer="threads")(
            delayed(_one_perm_mixr)(X, Y_flat, absolute, abs_method, indices, kernel)
            for indices in draws
        )
    return np.sort(mixr_dist)

# -------------------- public API --------------------
def cibersort(input_path, perm=100, QN=False, absolute=False, abs_method='sig.score', n_jobs=1, *, seed=123):
    """
    Run CIBERSORT-like deconvolution.
    - input_path: mixture matrix file (rows=genes, cols=samples)
    - perm: number of permutations for p-value estimation
    - seed: integer permutation seed (123 matches the IOBR benchmark)
    - QN: apply quantile normalization (typical for microarrays; often False for RNA-seq)
    - absolute / abs_method: absolute mode options (compatible naming only)
    - n_jobs: parallel workers for permutations and per-sample solving
    Returns a DataFrame indexed by sample with per-celltype weights and stats.
    """
    # 1) Load signature and mixture
    resource_pkg = 'iobrpy.resources'
    lm22_path = files(resource_pkg).joinpath('lm22.txt')
    # Robust whitespace parsing for LM22 (space-delimited text)
    sig_df = pd.read_csv(lm22_path, sep=r'\s+', float_precision='round_trip', index_col=0)
    # Sniff as before, then preserve decimal input precision with the C parser.
    with get_handle(input_path, 'r', compression='infer', encoding='utf-8-sig') as handles:
        stream = handles.handle
        header = next((line for line in stream if line.strip()), '')
        delimiter = csv.Sniffer().sniff(header).delimiter
        stream.seek(0)
        mix_df = pd.read_csv(stream, sep=delimiter, float_precision='round_trip', index_col=0)
    print(f"Loading mixture matrix from: {input_path} (this may take a while)...", flush=True)
    print(f"Mixture matrix loaded: {mix_df.shape[0]} genes × {mix_df.shape[1]} samples.", flush=True)

    # Ensure unique gene names to avoid accidental collapse later
    mix_df.index = make_unique(mix_df.index)

    # 2) Order by gene name
    sig_df = sig_df.sort_index()
    mix_df = mix_df.sort_index()

    # 3) Back-transform if mixture looks log2-like (heuristic)
    Y = mix_df.to_numpy(dtype=np.float64, copy=True)   # G x N
    if np.max(Y) < 50:  # typical log2 TPM values are < ~20
        np.exp2(Y, out=Y)

    # 4) Optional quantile normalization (columns = samples)
    if QN:
        Y = quantile_normalize_fast(Y)

    # 5) Store the pre-standardization mixture matrix for absolute mode scaling
    Yorig = np.array(Y, copy=True)
    Ymedian = max(float(np.median(Yorig)), 1.0)

    # 6) Intersect genes
    mix_common_mask = mix_df.index.isin(sig_df.index)
    mix_common = mix_df.index[mix_common_mask]
    if len(mix_common) == 0:
        raise ValueError("No overlapping genes found between signature and mixture matrices.")
    Y = Y[mix_common_mask]
    mix_df = mix_df.loc[mix_common]
    sig_df = sig_df.loc[mix_df.index]

    # 7) To ndarray (float64)
    X = sig_df.to_numpy(dtype=np.float64, copy=True)   # G x C
    Y = Y.astype(np.float64, copy=False)               # G x N

    # 8) Standardize signature globally (mean/std over all entries)
    if X.max() == X.min():
        raise ValueError("Signature matrix has zero variance.")
    X = zscore1d(X)
    kernel = _linear_kernel(X)

    # 9) Z-score mixture per sample (column-wise)
    Yz = np.column_stack([zscore1d(column) for column in Y.T])

    # 10) Build null distribution via permutations (parallel with progress)
    nulldist = do_perm(perm, X, Y, absolute, abs_method, n_jobs=n_jobs, kernel=kernel, seed=seed)

    # 11) Solve each sample in parallel (with progress)
    _, N = Yz.shape

    def _solve_one(i):
        res = core_alg(X, Yz[:, i], absolute, abs_method, kernel)
        return (
            res["w"],
            res.get("w_raw", res["w"]),
            res.get("w_raw_sum", float(np.sum(res["w"]))),
            res["mix_r"],
            res["mix_rmse"],
        )

    with tqdm_joblib(tqdm(total=N, desc="Deconvolving samples", unit="sample",
                          dynamic_ncols=True, mininterval=0.2)):
        outs = Parallel(n_jobs=max(1, int(n_jobs)), prefer="threads")(
            delayed(_solve_one)(i) for i in range(N)
        )

    # 10) Assemble results
    weights_norm = [o[0] for o in outs]
    weights_raw = [o[1] for o in outs]
    raw_sums = np.array([o[2] for o in outs])
    rs = np.array([o[3] for o in outs])
    rmses = np.array([o[4] for o in outs])

    if nulldist is not None:
        # IOBR uses the one-based rank of the closest null correlation.
        pvals = [1 - (np.argmin(np.abs(nulldist - r)) + 1) / len(nulldist) for r in rs]
    else:
        pvals = np.full(N, 9999.0, dtype=np.float32)

    rows = []
    for i in range(N):
        w = weights_norm[i]
        abs_score = None
        if absolute:
            if abs_method == "sig.score":
                w = w * (float(np.median(Y[:, i])) / Ymedian)
                abs_score = float(np.sum(w))
            elif abs_method == "no.sumto1":
                w = weights_raw[i]
                abs_score = float(raw_sums[i])
        row = list(w) + [float(pvals[i]), float(rs[i]), float(rmses[i])]
        if absolute:
            row.append(abs_score if abs_score is not None else float(np.sum(w)))
        rows.append(row)

    colnames = list(sig_df.columns) + ['P-value', 'Correlation', 'RMSE']
    if absolute:
        safe_method = abs_method.replace('.', '_')
        colnames.append(f'Absolute_score_({safe_method})')

    result_df = pd.DataFrame(rows, columns=colnames, index=mix_df.columns)
    return result_df

# -------------------- CLI entry (kept compatible) --------------------
if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True, dest="input_path", help="Path to mixture file")
    parser.add_argument("--perm", type=int, default=100, help="Number of permutations")
    parser.add_argument("--QN", type=lambda x: x.lower() == "true", default=False,
                        help="Quantile normalization (True/False, default: False)")
    parser.add_argument("--absolute", type=lambda x: x.lower() == "true", default=False, help="Absolute mode (True/False)")
    parser.add_argument("--abs_method", default="sig.score", choices=['sig.score', 'no.sumto1'], help="Absolute scoring method")
    parser.add_argument("--threads", type=int, default=1, help="Number of parallel threads (default=1)")
    parser.add_argument("--output", required=True, help="Output file path")
    args = parser.parse_args()

    df = cibersort(
        input_path=args.input_path,
        perm=args.perm,
        QN=args.QN,
        absolute=args.absolute,
        abs_method=args.abs_method,
        n_jobs=args.threads
    )
    if df is not None:
        # Keep column suffix compatible with your pipeline
        df.columns = [c + '_CIBERSORT' for c in df.columns]
        df.index.name = 'ID'
        delim = ',' if args.output.lower().endswith('.csv') else '\t'
        df.to_csv(args.output, sep=delim)
        print(f"[Done] Output written to {args.output}")
    else:
        print("[Error] No results generated")
