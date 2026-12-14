# src/iobrpy/bayesprism/bayesprism.py

import argparse
import csv
import gzip
from io import StringIO
from pathlib import Path
import numpy as np
import pandas as pd
from typing import Optional
from importlib.resources import files, as_file

from . import prism, extract, process_input
from .parallel import cpu_budget


DATA_PACKAGE = __package__  # "iobrpy.bayesprism"


def _load_csv_from_bp_data(filename: str, **read_kwargs) -> pd.DataFrame:
    """
    Load a CSV file from the bundled BP_data directory inside iobrpy.bayesprism.
    - For matrices (sc_dat, bk_dat): we want index_col=0 by default.
    - For label files (header=None): we do NOT set index_col, so we can use iloc[:, 0].
    """
    read_kwargs.setdefault("sep", ",")

    # Only set index_col=0 if user did NOT explicitly request header=None
    if not (read_kwargs.get("header", None) is None):
        read_kwargs.setdefault("index_col", 0)

    with as_file(files(DATA_PACKAGE) / "BP_data" / filename) as path:
        return pd.read_csv(path, **read_kwargs)


def _matrix_delimiter(path: Path) -> str:
    compressed = path.suffix.lower() == ".gz"
    extension = (path.with_suffix("") if compressed else path).suffix.lower()
    sep = "," if extension == ".csv" else "\t"
    if compressed and extension not in {".csv", ".tsv", ".txt"}:
        with gzip.open(path, "rt", encoding="utf-8-sig", newline="") as stream:
            header = stream.readline(65536)
        # Sample a wide header without parsing the whole matrix with the Python engine.
        sep = max((",", "\t"), key=lambda delim: len(next(csv.reader([header], delimiter=delim))))

    return sep


def _read_user_csv(path: Path, **read_kwargs) -> pd.DataFrame:
    return pd.read_csv(path, sep=_matrix_delimiter(path),
                       compression="gzip" if path.suffix.lower() == ".gz" else None, **read_kwargs)


def _read_count_matrix(path: Path, workers: int, *, fractional=False) -> pd.DataFrame:
    """Parse a dense numeric matrix in parallel, keeping row and gene order."""
    import pyarrow as pa
    import pyarrow.csv as arrow_csv

    header = _read_user_csv(path, nrows=0, index_col=0)
    delimiter = _matrix_delimiter(path)
    compression = "gzip" if path.suffix.lower() == ".gz" else None
    # Positional Arrow names also handle duplicate gene names and a blank ID header.
    read_options = arrow_csv.ReadOptions(use_threads=workers > 1, block_size=16 << 20,
                                         skip_rows=1, autogenerate_column_names=True)
    parse_options = arrow_csv.ParseOptions(delimiter=delimiter, newlines_in_values=True)

    def parse(number_type):
        types = {f"f{i}": number_type for i in range(1, len(header.columns) + 1)}
        types["f0"] = pa.string()
        with pa.input_stream(str(path), compression=compression) as stream:
            return arrow_csv.read_csv(stream, read_options=read_options, parse_options=parse_options,
                                      convert_options=arrow_csv.ConvertOptions(column_types=types))

    previous_threads = pa.cpu_count()
    try:
        pa.set_cpu_count(workers)
        try:
            table = parse(pa.float64() if fractional else pa.int32())
        except pa.ArrowInvalid as error:
            if fractional or "conversion error" not in str(error):
                raise
            # Some count files serialize integers as decimals or scientific notation.
            table = parse(pa.float64())
        # Apply the same ID inference as the pandas reader, including date-like
        # strings and zero-padded numeric IDs. Only the ID column goes through pandas.
        ids = StringIO()
        table.column(0).to_pandas().to_csv(ids, index=False, header=["ID"])
        ids.seek(0)
        index = pd.read_csv(ids, skip_blank_lines=False).iloc[:, 0]
        counts = table.remove_column(0).rename_columns(list(header.columns)).to_pandas(
            use_threads=workers > 1)
        counts.index = pd.Index(index.to_numpy(), name=header.index.name)
        return counts.astype(np.int32, copy=False)
    finally:
        pa.set_cpu_count(previous_threads)


def _map_bulk_gene_symbols(counts: pd.DataFrame, reference_genes: pd.Index) -> pd.DataFrame:
    """Map human Ensembl bulk IDs for symbol-based references, preserving counts."""
    ensembl_pattern = r"ENSG[0-9]{11}(?:\.[0-9]+)?(?:_PAR_Y)?"
    gene_ids = counts.index.astype(str)
    ensembl = gene_ids.str.fullmatch(ensembl_pattern)
    if not ensembl.any() or reference_genes.astype(str).str.fullmatch(ensembl_pattern).any():
        return counts

    resource = files("iobrpy.resources") / "count2tpm_data.pkl"
    with resource.open("rb") as stream:
        annotation = pd.DataFrame(pd.read_pickle(stream)["anno_grch38"])
    annotation = annotation.sort_values("eff_length", ascending=False).drop_duplicates("id")
    symbols = gene_ids[ensembl].str[:15].map(annotation.set_index("id")["symbol"])
    symbols = symbols.astype("string").str.strip().fillna("")
    symbols = symbols.where(symbols != "")
    if not symbols.notna().any():
        return counts

    gene_names = pd.Series(counts.index, dtype=object)
    gene_names.loc[ensembl] = symbols.to_numpy()
    star_summary = ["N_unmapped", "N_multimapping", "N_noFeature", "N_ambiguous"]
    keep = gene_names.notna() & ~gene_names.isin(star_summary)
    annotated = counts.iloc[keep.to_numpy()].copy(deep=False)
    annotated.index = pd.Index(gene_names[keep], name=counts.index.name)
    if annotated.index.has_duplicates:
        # As in count2tpm, keep the highest mean expression row for each symbol.
        ranked = np.argsort(-annotated.mean(axis=1).to_numpy(), kind="stable")
        unique = ~annotated.index[ranked].duplicated()
        annotated = annotated.iloc[np.sort(ranked[unique])]

    print(f"Mapped {symbols.notna().sum():,} of {ensembl.sum():,} human Ensembl gene IDs to symbols.")
    return annotated


def run_bayesprism(
    bulk_path: Path,
    out_dir: Path,
    n_cores: int,
    sc_dat_path: Optional[Path] = None,
    cell_state_labels_path: Optional[Path] = None,
    cell_type_labels_path: Optional[Path] = None,
    key: str = "Malignant_cells",
) -> None:
    """
    Core pipeline: load reference from BP_data, read bulk matrix, run BayesPrism,
    and write theta / theta_cv / Z_tumor to CSV files.

    Parameters
    ----------
    bulk_path : Path
        Path to bulk expression matrix (genes x samples).
    out_dir : Path
        Output directory where result CSVs will be written.
    n_cores : int
        Number of CPU cores passed to BayesPrism (n_cores).
    key : str, default "Malignant_cells"
        Tumor key passed through to `prism.Prism.new`. When using a custom
        single-cell reference (``--sc_dat``), you must supply a key that matches
        the malignant / tumor cell type in your reference.
    """
    with cpu_budget(n_cores) as workers:
        out_dir.mkdir(parents=True, exist_ok=True)

        # 1) Load reference data (bundled or user-provided)
        #    Make sure you have sc_dat.csv, cell_type_labels.csv,
        #    cell_state_labels.csv under BP_data if you do not pass custom files.
        print(f"Reading single-cell counts with a CPU limit of {workers} ...", flush=True)
        if sc_dat_path is not None:
            sc_dat = _read_count_matrix(sc_dat_path, workers)
        else:
            with as_file(files(DATA_PACKAGE) / "BP_data" / "sc_dat.csv") as path:
                sc_dat = _read_count_matrix(path, workers)
        print(f"Read {len(sc_dat):,} cells and {sc_dat.shape[1]:,} genes.", flush=True)

        if cell_type_labels_path is not None:
            cell_type_labels = list(
                _read_user_csv(cell_type_labels_path, header=None).iloc[:, 0]
            )
        else:
            cell_type_labels = list(
                _load_csv_from_bp_data("cell_type_labels.csv", header=None).iloc[:, 0]
            )

        if cell_state_labels_path is not None:
            cell_state_labels = list(
                _read_user_csv(cell_state_labels_path, header=None).iloc[:, 0]
            )
        else:
            cell_state_labels = list(
                _load_csv_from_bp_data("cell_state_labels.csv", header=None).iloc[:, 0]
            )

        # 2) Clean up reference genes (exactly as in tutorial)
        sc_dat_filtered = process_input.cleanup_genes(
            sc_dat,
            input_type="count.matrix",
            species="hs",
            gene_group=["Rb", "Mrp", "other_Rb", "chrM", "MALAT1", "chrX", "chrY"],
            exp_cells=5,
            n_cores=workers,
        )
        del sc_dat
        sc_dat_filtered_pc = process_input.select_gene_type(
            sc_dat_filtered, ["protein_coding"]
        )
        del sc_dat_filtered

        # 3) Harmonize bulk gene names before transposing to samples x genes.
        bulk_counts = _read_count_matrix(bulk_path, workers, fractional=True)
        mixture = _map_bulk_gene_symbols(bulk_counts, sc_dat_filtered_pc.columns).T
        del bulk_counts

        # 4) Run BayesPrism
        my_prism = prism.Prism.new(
            reference=sc_dat_filtered_pc,
            input_type="count.matrix",
            cell_type_labels=cell_type_labels,
            cell_state_labels=cell_state_labels,
            key=key,
            mixture=mixture,
            outlier_cut=0.01,
            outlier_fraction=0.1,
            n_cores=workers,
        )
        del sc_dat_filtered_pc

        bp_res = my_prism.run(n_cores=workers, update_gibbs=True)

        # 5) Extract outputs (same logic as in tutorial, but cell_name=Malignant_cells)
        theta = extract.get_fraction(bp_res, which_theta="final", state_or_type="type")
        theta_cv = bp_res.posterior_theta_f.theta_cv
        Z_tumor = extract.get_exp(bp_res, state_or_type="type", cell_name=key)

        # 6) Save as CSV files in the output directory
        theta_with_suffix = theta.add_suffix("_BayesPrism")
        theta_cv_with_suffix = theta_cv.add_suffix("_BayesPrism")

        theta_with_suffix.to_csv(out_dir / "theta.csv", index_label="ID")
        theta_cv_with_suffix.to_csv(out_dir / "theta_cv.csv", index_label="ID")

        # Z_tumor is an xarray.DataArray -> convert to pandas before saving
        if hasattr(Z_tumor, "to_pandas"):
            Z_tumor_df = Z_tumor.to_pandas()
        else:
            # Fallback: wrap as DataFrame
            Z_tumor_df = pd.DataFrame(Z_tumor)

        Z_tumor_df.to_csv(out_dir / "Z_tumor.csv")

def build_parser(parser: Optional[argparse.ArgumentParser] = None) -> argparse.ArgumentParser:
    """
    Build an ArgumentParser for the `iobrpy bayesprism` command.

    This is separated so that it can be re-used or tested.
    """
    if parser is None:
        parser = argparse.ArgumentParser(
            prog="iobrpy bayesprism",
            description="Run BayesPrism deconvolution using a bundled scRNA reference.",
        )

    parser.add_argument(
        "-i",
        "--input",
        dest="input",
        required=True,
        help=(
            "Bulk expression matrix file (genes x samples). "
            "CSV/TSV/.gz supported. Human Ensembl gene IDs are mapped to symbols "
            "when the reference uses gene symbols."
        ),
    )
    parser.add_argument(
        "-o",
        "--output",
        dest="output",
        required=True,
        help=(
            "Output directory for BayesPrism results "
            "(theta.csv, theta_cv.csv, Z_tumor.csv)."
        ),
    )
    parser.add_argument(
        "--threads",
        dest="threads",
        type=int,
        default=8,
        help="Maximum CPU cores for the full BayesPrism run (minimum 1).",
    )
    parser.add_argument(
        "--sc_dat",
        dest="sc_dat",
        help=(
            "Custom count matrix (cells x genes): CSV/TSV, optionally gzipped (.csv.gz, .tsv.gz, .gz). "
            "If omitted, the bundled BP_data/sc_dat.csv is used."
        ),
    )
    parser.add_argument(
        "--cell_state_labels",
        dest="cell_state_labels",
        help=(
            "Path to a custom cell_state_labels file (one label per line). "
            "If omitted, the bundled BP_data/cell_state_labels.csv is used."
        ),
    )
    parser.add_argument(
        "--cell_type_labels",
        dest="cell_type_labels",
        help=(
            "Path to a custom cell_type_labels file (one label per line). "
            "If omitted, the bundled BP_data/cell_type_labels.csv is used."
        ),
    )
    parser.add_argument(
        "--key",
        dest="key",
        help=(
            "Tumor key passed to prism.Prism.new. Required when providing "
            "custom single-cell data via --sc_dat. Defaults to "
            "'Malignant_cells' when using the bundled reference."
        ),
    )

    return parser


def main(argv=None) -> None:
    """
    CLI entry point for BayesPrism.

    This is called from the top-level `iobrpy` CLI, or can be called directly as
    `python -m iobrpy.bayesprism.bayesprism ...`.
    """
    parser = build_parser()
    args = parser.parse_args(argv)

    bulk_path = Path(args.input)
    out_dir = Path(args.output)
    n_cores = int(args.threads)
    if n_cores < 1:
        parser.error("--threads must be at least 1")

    sc_dat_path = Path(args.sc_dat) if args.sc_dat else None
    cell_state_labels_path = Path(args.cell_state_labels) if args.cell_state_labels else None
    cell_type_labels_path = Path(args.cell_type_labels) if args.cell_type_labels else None
    key = args.key or "Malignant_cells"

    if sc_dat_path is not None and args.key is None:
        parser.error("--key is required when using a custom single-cell reference (--sc_dat).")

    run_bayesprism(
        bulk_path,
        out_dir,
        n_cores,
        sc_dat_path=sc_dat_path,
        cell_state_labels_path=cell_state_labels_path,
        cell_type_labels_path=cell_type_labels_path,
        key=key,
    )

    print("BayesPrism finished.")
    print(f"Results were saved to: {out_dir.resolve()}")
