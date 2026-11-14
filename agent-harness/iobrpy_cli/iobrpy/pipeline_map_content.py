"""Result-content readers and format recognition.

Runtime hooks stay on the original module to preserve its public integration API.
"""

from __future__ import annotations

import gzip
import csv
import io
import math
import pickle
import re
from functools import lru_cache
from importlib.resources import files
from pathlib import Path
from typing import Any, Callable, Dict, Iterable, List, Optional, Set, Tuple

from . import pipeline_map as _host


def _is_text_like_result(relpath: str) -> bool:
    suffixes = [suffix.lower() for suffix in Path(relpath).suffixes]
    if not suffixes:
        return True
    if suffixes[-1] in {".csv", ".tsv", ".txt", ".tab", ".dat", ".json", ".html", ".out", ".sf", ".psi", ".tpm"}:
        return True
    if suffixes[-1] == ".gz" and (len(suffixes) == 1 or suffixes[-2] in {
        ".csv", ".tsv", ".txt", ".tab", ".dat", ".out", ".sf", ".psi", ".tpm", ".json", ".html"
    }):
        return True
    return False

def _read_text_preview(path: Path, *, max_chars: int = 64000) -> str:
    try:
        if path.suffix.lower() == ".gz":
            with gzip.open(path, "rt", encoding="utf-8", errors="ignore") as handle:
                return handle.read(max_chars)
        with path.open("r", encoding="utf-8", errors="ignore") as handle:
            preview = handle.read(max_chars)
            return "" if "\x00" in preview else preview
    except OSError:
        return ""

def _matches_marker_groups(text: str, marker_groups: Iterable[Iterable[str]]) -> bool:
    normalized = text.lower()
    return any(all(marker in normalized for marker in group) for group in marker_groups)

def _first_nonempty_lines(text: str, *, limit: int = 6) -> List[str]:
    lines = [line.strip() for line in text.splitlines() if line.strip()]
    return lines[:limit]

def _split_table_line(line: str) -> List[str]:
    delimiter = "\t" if "\t" in line else "," if "," in line else ";"
    return [item.strip() for item in next(csv.reader([line], delimiter=delimiter))]

@lru_cache(maxsize=256)
def _preview_table_rows(preview: str, *, limit: int = 3) -> List[List[str]]:
    text = preview.lstrip("\ufeff")
    first = next((line for line in text.splitlines() if line.strip()), "")
    delimiter = "\t" if "\t" in first else "," if "," in first else ";" if ";" in first else "\t"
    # Check data-row widths too: SUPPA omits the ID header, and sample
    # names may contain commas in otherwise tab- or semicolon-delimited files.
    best_score = (-1, -1)
    for candidate in ("\t", ",", ";"):
        try:
            sample = []
            for row in csv.reader(io.StringIO(text), delimiter=candidate):
                if any(item.strip() for item in row):
                    sample.append(row)
                if len(sample) >= 4:
                    break
            if len(sample) < 2 or len(sample[1]) < 2:
                continue
            width = len(sample[1])
            score = (int(len(sample[0]) in {width, width - 1} and all(len(row) == width for row in sample[1:])), width)
            if score > best_score:
                best_score, delimiter = score, candidate
        except csv.Error:
            continue
    rows: List[List[str]] = []
    try:
        for row in csv.reader(io.StringIO(text), delimiter=delimiter):
            if not any(item.strip() for item in row):
                continue
            rows.append([item.strip() for item in row])
            if len(rows) >= limit:
                break
    except csv.Error:
        return []
    return rows

def _preview_header(preview: str) -> List[str]:
    rows = _preview_table_rows(preview, limit=1)
    return rows[0] if rows else []

def _preview_feature_columns(preview: str) -> List[str]:
    header = _preview_header(preview)
    return header[1:] if len(header) >= 2 else []

def _lowered_columns(columns: Iterable[str]) -> List[str]:
    return [str(item).strip().lower() for item in columns if str(item).strip()]

def _preview_deconvolution_feature_columns(preview: str) -> List[str]:
    return _lowered_columns(_preview_feature_columns(preview))

def _looks_like_delimited_result_name(filename: str) -> bool:
    lowered = filename.lower()
    return lowered.endswith((".csv", ".tsv", ".txt", ".csv.gz", ".tsv.gz", ".txt.gz"))

def _canonical_deconvolution_method_id(method_id: str) -> str:
    lowered = str(method_id).strip().lower()
    if lowered == "ips":
        return "ips"
    return lowered

def _infer_deconvolution_method_ids_from_columns(columns: Iterable[str]) -> List[str]:
    feature_columns = _lowered_columns(columns)
    feature_set = set(feature_columns)
    detected: List[str] = []
    if sum(column.endswith("_cibersort") for column in feature_columns) >= 2:
        detected.append("cibersort")
    if len(feature_set.intersection(_host._IPS_SUFFIX_COLUMNS)) >= 2 or sum(column.endswith("_ips") for column in feature_columns) >= 5:
        detected.append("ips")
    estimate_suffix_count = sum(column.endswith("_estimate") for column in feature_columns)
    if (
        {"stromalscore_estimate", "immunescore_estimate", "estimatescore_estimate"}.issubset(feature_set)
        or {"stromalsignature_estimate", "immunesignature_estimate", "estimatescore_estimate"}.issubset(feature_set)
        or estimate_suffix_count >= 3
    ):
        detected.append("estimate")
    if sum(column.endswith("_mcpcounter") for column in feature_columns) >= 2:
        detected.append("mcpcounter")
    if sum(column.endswith("_quantiseq") for column in feature_columns) >= 2:
        detected.append("quantiseq")
    if sum(column.endswith("_epic") for column in feature_columns) >= 2:
        detected.append("epic")
    if any(column.endswith("_bayesprism") for column in feature_columns):
        detected.append("bayesprism")
    return detected

def _collect_merged_deconvolution_method_matches(preview_texts: Dict[str, str]) -> Dict[str, List[str]]:
    matches: Dict[str, List[str]] = {}
    for relpath, preview in preview_texts.items():
        if not _has_numeric_table_data(preview):
            continue
        for method_id in _infer_deconvolution_method_ids_from_columns(_preview_deconvolution_feature_columns(preview)):
            matches.setdefault(method_id, [])
            if relpath not in matches[method_id]:
                matches[method_id].append(relpath)
    return matches

def _looks_like_star_count_matrix_path(relpath: str) -> bool:
    lower = relpath.lower()
    filename = Path(relpath).name.lower()
    if not _looks_like_delimited_result_name(filename):
        return False
    if filename in {"biosample_count.txt", "biosample_counts.txt"}:
        return False
    if any(token in lower for token in ("star.count", "star_count", "readspergene", "featurecounts", "featurecount")):
        return True
    if not (_host._path_has_part_token(relpath, "star") or _host._path_has_exact_part(relpath, "02-star", "03-star", "04-star", "star")):
        return False
    return any(token in filename for token in ("count_matrix", "counts_matrix", "gene_count", "read_count"))

def _looks_like_hla_per_sample_result_path(relpath: str) -> bool:
    filename = Path(relpath).name.lower()
    if not _looks_like_delimited_result_name(filename):
        return False
    if not filename.endswith(("_result.tsv", "_result.csv", "_result.txt")):
        return False
    return _host._path_has_part_token(relpath, "hla", "spechla", "hlatyping", "hla_typing")

def _should_force_preview_result(relpath: str) -> bool:
    lower = relpath.lower()
    parts = set(_host._path_parts_lower(relpath))
    filename = Path(relpath).name.lower()
    if filename.endswith((".psi", ".psi.gz")):
        return True
    native_filenames = {
        str(name).strip().lower()
        for spec in _host._FUNCTION_DETECTION_SPECS
        for name in spec.get("native_filenames", [])
        if str(name).strip()
    }
    if filename in native_filenames:
        return True
    if _looks_like_star_count_matrix_path(relpath):
        return True
    if _looks_like_hla_per_sample_result_path(relpath):
        return True
    if _looks_like_delimited_result_name(filename) and any(
        token in lower
        for token in (
            "cibersort",
            "estimate",
            "mcpcounter",
            "quantiseq",
            "epic",
            "ips",
            "bayesprism",
            "deconvo",
            "tme_profile",
            "tme-profile",
            "lr_cal",
            "lr_scores",
            "hla_result",
            "hla.results",
            "hla.result",
            "trust4",
            "trust_",
            "tcrbcr",
            "airr",
            "cdr3",
            "immune_indices",
            "immdata",
        )
    ):
        return True
    if "tme_profile" in lower and _looks_like_delimited_result_name(filename):
        return True
    in_deconvolution_dir = bool(parts.intersection({"02-tme", "05-tme"}))
    if in_deconvolution_dir:
        if _looks_like_delimited_result_name(filename):
            return True
    if "deconvo_merged" in lower and _looks_like_delimited_result_name(Path(relpath).name):
        return True
    return False

def _looks_like_confident_tpm_path_match(relpath: str) -> bool:
    filename = Path(relpath).name.lower()
    if filename in {"transcript_tpm.tsv", "transcript_tpm.tsv.gz", "events.tpm"}:
        return False
    return (
        "tpm" in filename
        or filename in {"prepare_salmon.csv", "prepare_salmon.tsv", "count2tpm.csv", "count2tpm.tsv"}
    )

@lru_cache(maxsize=1)
def _load_pickled_resource(filename: str) -> Any:
    try:
        with files("iobrpy.resources").joinpath(filename).open("rb") as handle:
            return pickle.load(handle)
    except Exception:
        repo_resource_path = Path(_host.__file__).resolve().parents[3] / "src" / "iobrpy" / "resources" / filename
        try:
            with repo_resource_path.open("rb") as handle:
                return pickle.load(handle)
        except Exception:
            return None

def _looks_like_gene_list(value: Any) -> bool:
    if isinstance(value, (list, tuple, set, frozenset)):
        return True
    if isinstance(value, (str, bytes, dict)):
        return False
    tolist = getattr(value, "tolist", None)
    if callable(tolist):
        try:
            return isinstance(tolist(), list)
        except Exception:
            return False
    return False

def _collect_signature_name_variants(obj: Any, *, group_name: str = "", names: Optional[Set[str]] = None) -> Set[str]:
    collected = names if names is not None else set()
    if isinstance(obj, dict):
        for key, value in obj.items():
            key_str = str(key).strip()
            if isinstance(value, dict):
                _collect_signature_name_variants(value, group_name=key_str or group_name, names=collected)
                continue
            if not key_str or not _looks_like_gene_list(value):
                continue
            collected.add(key_str.lower())
            if group_name:
                collected.add(f"{key_str}__{group_name}".lower())
    return collected

@lru_cache(maxsize=1)
def _known_signature_score_columns() -> Set[str]:
    raw = _load_pickled_resource("calculate_data.pkl")
    names = _collect_signature_name_variants(raw)
    if "tmescorea_cir" in names and "tmescoreb_cir" in names:
        names.add("tmescore_cir")
    if "tmescorea_plus" in names and "tmescoreb_plus" in names:
        names.add("tmescore_plus")
    derived = set(names)
    for suffix in ("_pca", "_zscore", "_ssgsea"):
        derived.update(f"{name}{suffix}" for name in names)
    return derived

def _coerce_string_list(value: Any) -> List[str]:
    if isinstance(value, str):
        return [value] if value else []
    if isinstance(value, (list, tuple, set, frozenset)):
        return [str(item) for item in value if str(item)]
    return []

def _lr_output_columns_for_network(network: Dict[str, Any], group_lrpairs: Iterable[Dict[str, Any]]) -> List[str]:
    ligands = _coerce_string_list(network.get("ligands", []))
    receptors = _coerce_string_list(network.get("receptors", []))
    raw_pairs: List[str] = []
    seen_pairs: Set[str] = set()
    for ligand, receptor in zip(ligands, receptors):
        pair = f"{ligand}_{receptor}"
        if pair not in seen_pairs:
            seen_pairs.add(pair)
            raw_pairs.append(pair)

    cols = list(raw_pairs)
    for group in group_lrpairs:
        if not isinstance(group, dict):
            continue
        main = str(group.get("main", "")).strip()
        if not main:
            continue
        combo = str(group.get("combo_name", "")).strip() or main
        cols = [combo if column == main else column for column in cols]
        remove_items = set(_coerce_string_list(group.get("involved_pairs", [])))
        if remove_items:
            cols = [column for column in cols if column not in remove_items]

    deduped: List[str] = []
    seen: Set[str] = set()
    for column in cols:
        if column not in seen:
            seen.add(column)
            deduped.append(column)
    return deduped

@lru_cache(maxsize=1)
def _known_ligand_receptor_columns() -> Set[str]:
    raw = _load_pickled_resource("lr_data.pkl")
    if not isinstance(raw, dict):
        return set()
    networks = raw.get("intercell_networks", {})
    group_lrpairs = raw.get("group_lrpairs", [])
    if not isinstance(networks, dict):
        return set()

    columns: Set[str] = set()
    for network in networks.values():
        if not isinstance(network, dict):
            continue
        columns.update(column.lower() for column in _lr_output_columns_for_network(network, group_lrpairs))
    return columns

_ENSEMBL_GENE_ID_PATTERN = re.compile(r"^ENS(?:[A-Z]{0,6})?(?:G|T|P|R)?\d+(?:\.\d+)?$", flags=re.IGNORECASE)

_ENTREZ_GENE_ID_PATTERN = re.compile(r"^\d{2,9}$")

_GENE_SYMBOL_PATTERN = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]{1,31}$")

_SAMPLE_LIKE_IDENTIFIER_PATTERN = re.compile(
    r"^(?:sample(?:[-_].*)?|patient(?:[-_].*)?|tcga[-_].*|gsm\d+$|srr\d+$|err\d+$|drr\d+$|srx\d+$|erx\d+$|drx\d+$|[sp]\d{1,4}$)",
    flags=re.IGNORECASE,
)

def _looks_like_sample_identifier(value: str) -> bool:
    token = str(value).strip()
    return bool(token and _SAMPLE_LIKE_IDENTIFIER_PATTERN.match(token))

def _looks_like_gene_identifier(value: str) -> bool:
    token = str(value).strip()
    if not token:
        return False
    if re.match(r"^ENST\d", token):
        return False
    if _looks_like_sample_identifier(token):
        return False
    if token.count("-") >= 3 or token.count("_") >= 3:
        return False
    if _ENSEMBL_GENE_ID_PATTERN.match(token) or _ENTREZ_GENE_ID_PATTERN.match(token):
        return True
    if not _GENE_SYMBOL_PATTERN.match(token):
        return False
    letters = sum(char.isalpha() for char in token)
    return letters >= 2

def _suppa_psi_kind(preview: str) -> str:
    lines = [line for line in preview.splitlines() if line.strip()]
    if len(lines) < 2:
        return ""
    # A bounded preview may end halfway through its last data row.
    if len(preview) == 64000 and not preview.endswith("\n"):
        lines = lines[:-1]
    parsed = _preview_table_rows("\n".join(lines), limit=len(lines))
    if len(parsed) < 2:
        return ""
    header, rows = parsed[0], parsed[1:]
    if not rows or len(rows[0]) < 2:
        return ""
    width = len(rows[0])
    if len(header) == width:
        if _looks_like_sample_identifier(header[0]):
            return ""
        header = header[1:]
    # Native SUPPA omits the ID column label in its header.
    if len(header) != width - 1 or any(not name.strip() for name in header):
        return ""
    if len(set(header)) != len(header):
        return ""
    kind = ""
    has_finite = False
    for row in rows:
        if len(row) != width:
            return ""
        if re.fullmatch(r"[^;\s]+;(?:SE|A3|A5|RI|MX|AF|AL):[^\s]+", row[0]):
            row_kind = "event"
        elif re.fullmatch(r"ENSG[\w.-]+;ENST[\w.-]+", row[0]):
            row_kind = "isoform"
        else:
            return ""
        if kind and kind != row_kind:
            return ""
        kind = row_kind
        for item in row[1:]:
            if item.strip().lower() in {"na", "nan"}:
                continue
            try:
                value = float(item)
            except ValueError:
                return ""
            if not math.isfinite(value) or not 0 <= value <= 1:
                return ""
            has_finite = True
    return kind if has_finite else ""


def _looks_like_suppa_event_psi(preview: str) -> bool:
    return _suppa_psi_kind(preview) == "event"


def _looks_like_fastp_report(preview: str) -> bool:
    lower = preview.lower()
    return (
        ("before_filtering" in lower and "after_filtering" in lower)
        or ("fastp report" in lower)
        or ("duplication" in lower and "filtering_result" in lower)
    )

def _looks_like_salmon_quant(preview: str) -> bool:
    lines = _first_nonempty_lines(preview, limit=2)
    if not lines:
        return False
    header = [item.lower() for item in _split_table_line(lines[0])]
    return header[:5] == ["name", "length", "effectivelength", "tpm", "numreads"]

def _looks_like_star_reads_per_gene(preview: str) -> bool:
    lines = _first_nonempty_lines(preview, limit=6)
    if len(lines) < 4:
        return False
    return lines[0].startswith("N_unmapped") and any(line.startswith("N_multimapping") for line in lines[:4])

def _looks_like_featurecounts_matrix(preview: str) -> bool:
    lines = _first_nonempty_lines(preview, limit=3)
    if not lines:
        return False
    lower = lines[0].lower()
    return lower.startswith("geneid") and "strand" in lower and "length" in lower

def _looks_like_expression_matrix(preview: str) -> bool:
    rows = _preview_table_rows(preview, limit=3)
    if len(rows) < 2:
        return False
    header = rows[0]
    row = rows[1]
    if len(header) < 2 or len(row) < 2:
        return False
    first = header[0].lower().replace(" ", "").replace("_", "")
    if first not in {"gene", "genes", "geneid", "genesymbol", "symbol", "name", "feature", "ensembl", "id", "genename", "transcript", "transcriptid", ""}:
        return False
    numeric_like = 0
    for item in row[1: min(len(row), 5)]:
        try:
            float(item)
            numeric_like += 1
        except ValueError:
            pass
    required_numeric = 2 if len(row) >= 3 else 1
    return numeric_like >= required_numeric

def _looks_like_tpm_like_expression_matrix(preview: str) -> bool:
    rows = _preview_table_rows(preview, limit=4)
    if len(rows) < 2 or not _looks_like_expression_matrix(preview):
        return False
    data_rows = [row for row in rows[1:] if len(row) >= 2]
    if not data_rows:
        return False
    if sum(_looks_like_sample_identifier(row[0]) for row in data_rows[:3]) >= 2:
        return False
    gene_like_rows = sum(_looks_like_gene_identifier(row[0]) for row in data_rows[:3])
    required_gene_like_rows = 2 if len(data_rows) >= 2 else 1
    return gene_like_rows >= required_gene_like_rows

def _looks_like_count_matrix(preview: str) -> bool:
    rows = _preview_table_rows(preview, limit=3)
    if len(rows) < 2:
        return False
    header = rows[0]
    row = rows[1]
    if len(header) < 2 or len(row) < 2:
        return False
    first = _host._normalize_token(header[0])
    if first not in {"gene", "genes", "geneid", "genesymbol", "symbol", "name", "feature", "ensembl", "id", "genename"}:
        return False
    numeric_values: List[float] = []
    for item in row[1: min(len(row), 6)]:
        try:
            value = float(item)
            if math.isfinite(value) and value >= 0:
                numeric_values.append(value)
        except ValueError:
            continue
    required_numeric = 2 if len(row) >= 3 else 1
    if len(numeric_values) < required_numeric:
        return False
    integer_like = sum(abs(value - round(value)) < 1e-9 for value in numeric_values)
    return integer_like >= required_numeric

def _looks_like_signature_scoring(preview: str) -> bool:
    feature_columns = _lowered_columns(_preview_feature_columns(preview))
    known_columns = _known_signature_score_columns()
    recognized = [column for column in feature_columns if column in known_columns]
    return bool(recognized and (len(recognized) >= 2 or len(feature_columns) == 1))


def _has_numeric_table_data(preview: str) -> bool:
    rows = _preview_table_rows(preview, limit=3)
    if len(rows) < 2:
        return False
    for row in rows[1:]:
        if len(row) != len(rows[0]):
            continue
        for item in row[1:]:
            try:
                if math.isfinite(float(item)):
                    return True
            except ValueError:
                continue
    return False

def _looks_like_cibersort_output(preview: str) -> bool:
    feature_columns = _lowered_columns(_preview_feature_columns(preview))
    if sum(column.endswith("_cibersort") for column in feature_columns) >= 2:
        return True
    lower = preview.lower()
    return (
        _matches_marker_groups(preview, [["b cells naive", "t cells cd8"], ["p-value", "rmse"]])
        or "_cibersort" in lower
    )

def _looks_like_ips_output(preview: str) -> bool:
    feature_columns = set(_lowered_columns(_preview_feature_columns(preview)))
    if {"az_ips", "cp_ips", "ec_ips", "mhc_ips", "sc_ips"}.issubset(feature_columns):
        return True
    if sum(column.endswith("_ips") for column in feature_columns) >= 5:
        return True
    lower = preview.lower()
    lines = _first_nonempty_lines(preview, limit=2)
    if not lines:
        return False
    header_tokens = {item.strip().lower() for item in _split_table_line(lines[0])}
    return (
        {"az", "cp", "ec", "mhc", "sc"}.issubset(header_tokens)
        or any("immunophenoscore" in item for item in header_tokens)
        or "_ips" in lower
    )

def _looks_like_estimate_output(preview: str) -> bool:
    feature_columns = _preview_deconvolution_feature_columns(preview)
    return "estimate" in _infer_deconvolution_method_ids_from_columns(feature_columns)

def _looks_like_mcpcounter_output(preview: str) -> bool:
    feature_columns = _preview_deconvolution_feature_columns(preview)
    return "mcpcounter" in _infer_deconvolution_method_ids_from_columns(feature_columns)

def _looks_like_quantiseq_output(preview: str) -> bool:
    feature_columns = _lowered_columns(_preview_feature_columns(preview))
    if sum(column.endswith("_quantiseq") for column in feature_columns) >= 2:
        return True
    lower = preview.lower()
    return (
        _matches_marker_groups(preview, [["m1 macrophages", "m2 macrophages", "tregs"], ["b cells", "nk cells"]])
        or "_quantiseq" in lower
    )

def _looks_like_epic_output(preview: str) -> bool:
    feature_columns = _lowered_columns(_preview_feature_columns(preview))
    if sum(column.endswith("_epic") for column in feature_columns) >= 2:
        return True
    lower = preview.lower()
    return (
        _matches_marker_groups(preview, [["bcells", "cd4_tcells", "cd8_tcells"], ["endothelial", "macrophages", "tumor"]])
        or "_epic" in lower
    )

def _looks_like_bayesprism_output(preview: str) -> bool:
    feature_columns = _lowered_columns(_preview_feature_columns(preview))
    if any(column.endswith("_bayesprism") for column in feature_columns):
        return True
    lower = preview.lower()
    return (
        _matches_marker_groups(preview, [["bayesprism"], ["cell_type_fraction", "theta"]])
        or "_bayesprism" in lower
    )

def _looks_like_clustering_output(preview: str) -> bool:
    rows = _preview_table_rows(preview, limit=3)
    if not rows:
        return False
    header_tokens = set(_lowered_columns(rows[0]))
    if "cluster" in header_tokens and header_tokens.intersection({"id", "sample", "samples", "name"}):
        if len(rows) >= 2 and len(rows[1]) >= 2 and re.search(r"\btme\d+\b", rows[1][1], flags=re.IGNORECASE):
            return True
        return True
    lower = ",".join(rows[0]).lower()
    return ("cluster" in lower or "subtype" in lower or "nmf" in lower) and "sample" in lower

def _looks_like_ligand_receptor_output(preview: str) -> bool:
    feature_columns = _lowered_columns(_preview_feature_columns(preview))
    known_columns = _known_ligand_receptor_columns()
    recognized = [column for column in feature_columns if column in known_columns]
    return bool(recognized and (len(recognized) >= 2 or len(feature_columns) == 1))

_HLA_ALLELE_PATTERN = re.compile(
    r"\b(?:HLA[-_ ]?)?(?:A|B|C|E|F|G|DPA1|DPB1|DQA1|DQB1|DRA|DRB1|DRB3|DRB4|DRB5)\*?\d{1,3}(?::\d{1,3}){1,3}[A-Z]?\b",
    flags=re.IGNORECASE,
)

_HLA_SAMPLE_HEADER_TOKENS = {
    "sample",
    "samples",
    "sampleid",
    "sample_id",
    "id",
    "patient",
    "patientid",
    "patient_id",
}

_HLA_CLASS_I_HEADER_GROUPS = [
    {"a1", "hlaa1"},
    {"a2", "hlaa2"},
    {"b1", "hlab1"},
    {"b2", "hlab2"},
]

_HLA_LOCUS_HEADER_TOKENS = {
    "a",
    "b",
    "c",
    "a1",
    "a2",
    "b1",
    "b2",
    "c1",
    "c2",
    "hlaa",
    "hlab",
    "hlac",
    "hlaa1",
    "hlaa2",
    "hlab1",
    "hlab2",
    "hlac1",
    "hlac2",
    "drb1",
    "drb3",
    "drb4",
    "drb5",
    "dqa1",
    "dqb1",
    "dpa1",
    "dpb1",
    "classi",
    "classii",
}

_TCR_BCR_HEADER_TOKEN_GROUPS = {
    "airr_calls": [{"vcall", "vgene"}, {"jcall", "jgene"}, {"junctionaa", "cdr3aa", "cdr3"}],
    "clonotype_table": [{"rawclonotypeid", "clonotypeid", "cloneid", "clonotype"}, {"cdr3", "cdr3aa"}, {"productive", "count", "frequency", "fraction"}],
    "contig_annotation": [{"barcode", "cellid", "cellbarcode"}, {"chain", "locus"}, {"cdr3", "cdr3aa", "junctionaa"}],
}

_TCR_BCR_CHAIN_TOKENS = {
    "tra",
    "trb",
    "trg",
    "trd",
    "igh",
    "igk",
    "igl",
    "tcra",
    "tcrb",
    "tcrg",
    "tcrd",
    "bcr",
}

_EXTERNAL_HINT_CONFIDENCE_RANK = {"low": 1, "medium": 2, "high": 3}

def _has_tcr_bcr_repertoire_context(relpath: str) -> bool:
    lower = relpath.lower()
    if _host._path_has_part_token(
        relpath,
        "mixcr",
        "trust4",
        "tcr",
        "bcr",
        "airr",
        "vdj",
        "clonotype",
        "clonotypes",
        "cdr3",
        "immunarch",
        "immunearch",
    ):
        return True
    return any(
        token in lower
        for token in (
            ".clones_",
            ".clonotypes",
            "contig_annotation",
            "consensus_annotation",
            "rearrangement",
            "immune_indices",
            "immdata",
        )
    )

def _has_explicit_hla_result_context(relpath: str) -> bool:
    lower = relpath.lower()
    return (
        _host._path_has_part_token(relpath, "hla", "spechla", "extracthlaread", "hla_typing")
        or "hla_result" in lower
        or "hlafinal.type" in lower
        or "hla.result" in lower
        or "hla.results" in lower
    )

def _has_non_hla_downstream_context(relpath: str) -> bool:
    lower = relpath.lower()
    return any(
        token in lower
        for token in (
            "01-signatures",
            "04-signatures",
            "signature",
            "calculate_sig_score",
            "02-tme",
            "05-tme",
            "deconvo",
            "cibersort",
            "estimate",
            "mcpcounter",
            "quantiseq",
            "epic",
            "ips",
            "bayesprism",
            "03-lr_cal",
            "06-lr_cal",
            "lr_cal",
            "lr_scores",
            "tme_cluster",
            "cluster",
            "03-tpm",
            "tpm_matrix",
            "prepare_salmon",
            "count2tpm",
        )
    )

def _preview_header_tokens(preview: str) -> List[str]:
    lines = _first_nonempty_lines(preview, limit=1)
    if not lines:
        return []
    return [_host._normalize_token(item) for item in _split_table_line(lines[0]) if item.strip()]

def _contains_token_group(header_tokens: Set[str], groups: Iterable[Set[str]]) -> bool:
    for options in groups:
        if not header_tokens.intersection(options):
            return False
    return True

def _external_hla_hint_profile(
    relpath: str,
    preview: str,
    *,
    include_path_signals: bool = True,
) -> Optional[Dict[str, Any]]:
    if _has_tcr_bcr_repertoire_context(relpath):
        return None
    if _has_non_hla_downstream_context(relpath) and not _has_explicit_hla_result_context(relpath):
        return None

    header_tokens = set(_preview_header_tokens(preview))
    lower_preview = preview.lower()
    lower_path = relpath.lower()
    matched_signal_ids: List[str] = []
    matched_signal_labels: List[str] = []
    inference_basis: List[str] = []
    likely_tool_families: List[str] = []

    def add_signal(signal_id: str, label: str, basis: str) -> None:
        matched_signal_ids.append(signal_id)
        matched_signal_labels.append(label)
        inference_basis.append(basis)

    has_sample_header = bool(header_tokens.intersection(_HLA_SAMPLE_HEADER_TOKENS))
    has_class_i_pairs = _contains_token_group(header_tokens, _HLA_CLASS_I_HEADER_GROUPS)
    if has_sample_header and has_class_i_pairs:
        add_signal(
            "merged_hla_header_signature",
            "Header looks like a merged per-sample HLA typing table.",
            "header_signature",
        )

    locus_header_tokens = sorted(header_tokens.intersection(_HLA_LOCUS_HEADER_TOKENS))
    if len(locus_header_tokens) >= 3:
        add_signal(
            "hla_locus_header_signature",
            "Header contains multiple HLA locus columns.",
            "header_signature",
        )

    allele_matches = _host._dedupe_terms(_HLA_ALLELE_PATTERN.findall(preview), limit=6)
    if len(allele_matches) >= 2:
        add_signal(
            "hla_allele_pattern",
            "Content contains HLA allele-like strings such as A*02:01.",
            "allele_pattern",
        )

    if "class ii" in lower_preview or "classi" in lower_preview or "classii" in lower_preview:
        add_signal(
            "hla_class_annotation",
            "Content mentions HLA class I/II style annotations.",
            "content_signature",
        )

    if include_path_signals:
        if "optitype" in lower_path:
            likely_tool_families.append("OptiType-like HLA typing output")
            inference_basis.append("filename_pattern")
        elif "arcas" in lower_path:
            likely_tool_families.append("arcasHLA-like HLA typing output")
            inference_basis.append("filename_pattern")
        elif "xhla" in lower_path:
            likely_tool_families.append("xHLA-like HLA typing output")
            inference_basis.append("filename_pattern")
        elif "hlahd" in lower_path:
            likely_tool_families.append("HLA-HD-like HLA typing output")
            inference_basis.append("filename_pattern")
        elif any(token in lower_path for token in ("hla", "genotype")):
            likely_tool_families.append("generic HLA typing output")
            inference_basis.append("filename_pattern")

    if not matched_signal_ids and not likely_tool_families:
        return None

    if has_sample_header and has_class_i_pairs and allele_matches:
        confidence = "high"
        result_kind_id = "merged_sample_level_hla_table"
        result_kind_label = "merged sample-level HLA typing table"
    elif allele_matches or len(locus_header_tokens) >= 3:
        confidence = "medium"
        result_kind_id = "hla_typing_result_table"
        result_kind_label = "HLA typing result table"
    else:
        confidence = "low"
        result_kind_id = "hla_related_output"
        result_kind_label = "HLA-related output"

    if not likely_tool_families:
        if result_kind_id == "merged_sample_level_hla_table":
            likely_tool_families.append("merged HLA typing summary from an external workflow")
        else:
            likely_tool_families.append("external HLA typing family output")

    return {
        "analysis_family_id": "external_hla_family",
        "analysis_family_label": "External HLA typing family",
        "confidence": confidence,
        "inference_basis": _host._dedupe_terms(inference_basis, limit=6),
        "matched_signal_ids": _host._dedupe_terms(matched_signal_ids, limit=8),
        "matched_signal_labels": _host._dedupe_terms(matched_signal_labels, limit=8),
        "result_kind_id": result_kind_id,
        "result_kind_label": result_kind_label,
        "likely_tool_families": _host._dedupe_terms(likely_tool_families, limit=6),
        "header_tokens": locus_header_tokens[:8],
        "allele_examples": allele_matches[:4],
        "family_summary": (
            "This looks like an external HLA typing result family. It may be reusable for interpretation, but it does not prove that native iobrpy hla_typing or spechla was run."
        ),
        "preview_excerpt": _host._preview_excerpt(preview) if preview else "",
        "path": relpath,
    }

def _external_tcr_bcr_hint_profile(
    relpath: str,
    preview: str,
    *,
    include_path_signals: bool = True,
) -> Optional[Dict[str, Any]]:
    header_tokens = set(_preview_header_tokens(preview))
    lower_preview = preview.lower()
    lower_path = relpath.lower()
    matched_signal_ids: List[str] = []
    matched_signal_labels: List[str] = []
    inference_basis: List[str] = []
    likely_tool_families: List[str] = []

    def add_signal(signal_id: str, label: str, basis: str) -> None:
        matched_signal_ids.append(signal_id)
        matched_signal_labels.append(label)
        inference_basis.append(basis)

    if _contains_token_group(header_tokens, _TCR_BCR_HEADER_TOKEN_GROUPS["airr_calls"]):
        add_signal(
            "airr_style_rearrangement_header",
            "Header looks like an AIRR-style rearrangement table.",
            "header_signature",
        )

    if _contains_token_group(header_tokens, _TCR_BCR_HEADER_TOKEN_GROUPS["clonotype_table"]):
        add_signal(
            "clonotype_table_header",
            "Header looks like a clonotype or clone abundance table.",
            "header_signature",
        )

    if _contains_token_group(header_tokens, _TCR_BCR_HEADER_TOKEN_GROUPS["contig_annotation"]):
        add_signal(
            "contig_annotation_header",
            "Header looks like a contig or cell-level VDJ annotation table.",
            "header_signature",
        )

    if any(metric in lower_preview for metric in ("shannon", "simpson", "clonality", "evenness")):
        add_signal(
            "repertoire_diversity_metrics",
            "Content contains repertoire diversity metrics such as Shannon or Simpson.",
            "content_signature",
        )

    if any(token in lower_preview for token in ("cdr3", "cdr3aa", "junction_aa")) and any(
        token in lower_preview for token in ("v_gene", "j_gene", "v_call", "j_call", "productive")
    ):
        add_signal(
            "cdr3_vj_signature",
            "Content contains CDR3 plus V/J gene style repertoire annotations.",
            "content_signature",
        )

    chain_examples = _host._dedupe_terms(
        [token for token in _TCR_BCR_CHAIN_TOKENS if token in lower_preview or token in header_tokens],
        limit=6,
    )
    if chain_examples:
        add_signal(
            "immune_receptor_chain_tokens",
            "Content contains TCR/BCR chain or locus tokens.",
            "content_signature",
        )

    if include_path_signals:
        if "mixcr" in lower_path:
            likely_tool_families.append("MiXCR-like clonotype output")
            inference_basis.append("filename_pattern")
        elif "immunarch" in lower_path or "immunarch" in lower_preview:
            likely_tool_families.append("immunarch-style repertoire summary")
            inference_basis.append("filename_pattern")
        elif "airr" in lower_path:
            likely_tool_families.append("AIRR-format rearrangement output")
            inference_basis.append("filename_pattern")
        elif any(token in lower_path for token in ("vdj", "contig", "clonotype", "cdr3")):
            likely_tool_families.append("generic repertoire-analysis output")
            inference_basis.append("filename_pattern")

    if {"count", "frequency"}.issubset(header_tokens) and header_tokens.intersection({"cdr3aa", "cdr3nt", "cdr3"}) and header_tokens.intersection({"v", "d", "j", "c"}):
        add_signal(
            "trust4_report_header",
            "Header looks like a TRUST4 repertoire report table.",
            "header_signature",
        )

    if not matched_signal_ids and not likely_tool_families:
        return None

    if "airr_style_rearrangement_header" in matched_signal_ids or "clonotype_table_header" in matched_signal_ids or "trust4_report_header" in matched_signal_ids:
        confidence = "high"
    elif "cdr3_vj_signature" in matched_signal_ids or "repertoire_diversity_metrics" in matched_signal_ids:
        confidence = "medium"
    else:
        confidence = "low"

    if "airr_style_rearrangement_header" in matched_signal_ids:
        result_kind_id = "airr_rearrangement_table"
        result_kind_label = "AIRR-style rearrangement table"
    elif "trust4_report_header" in matched_signal_ids:
        result_kind_id = "trust4_repertoire_report"
        result_kind_label = "TRUST4 repertoire report table"
    elif "clonotype_table_header" in matched_signal_ids:
        result_kind_id = "clonotype_abundance_table"
        result_kind_label = "clonotype abundance table"
    elif "contig_annotation_header" in matched_signal_ids:
        result_kind_id = "vdj_contig_annotation_table"
        result_kind_label = "VDJ contig annotation table"
    elif "repertoire_diversity_metrics" in matched_signal_ids:
        result_kind_id = "repertoire_diversity_summary"
        result_kind_label = "repertoire diversity summary"
    else:
        result_kind_id = "tcr_bcr_related_output"
        result_kind_label = "TCR/BCR-related output"

    if not likely_tool_families:
        likely_tool_families.append("external TCR/BCR repertoire family output")

    return {
        "analysis_family_id": "external_tcr_bcr_family",
        "analysis_family_label": "External TCR/BCR repertoire family",
        "confidence": confidence,
        "inference_basis": _host._dedupe_terms(inference_basis, limit=6),
        "matched_signal_ids": _host._dedupe_terms(matched_signal_ids, limit=8),
        "matched_signal_labels": _host._dedupe_terms(matched_signal_labels, limit=8),
        "result_kind_id": result_kind_id,
        "result_kind_label": result_kind_label,
        "likely_tool_families": _host._dedupe_terms(likely_tool_families, limit=6),
        "header_tokens": sorted(header_tokens.intersection({"barcode", "chain", "cdr3", "cdr3aa", "junctionaa", "vcall", "vgene", "jcall", "jgene", "productive", "rawclonotypeid", "clonotypeid"}))[:8],
        "chain_examples": chain_examples[:4],
        "family_summary": (
            "This looks like an external TCR/BCR repertoire-analysis result family. It may be reusable for interpretation, but it does not prove that native iobrpy trust4 was run."
        ),
        "preview_excerpt": _host._preview_excerpt(preview) if preview else "",
        "path": relpath,
    }

def _external_hint_profile(
    relpath: str,
    preview: str,
    hint_id: str,
    *,
    include_path_signals: bool = True,
    respect_native_context: bool = True,
) -> Optional[Dict[str, Any]]:
    if hint_id == "external_hla":
        if respect_native_context and _host._has_iobrpy_context(relpath, "hla"):
            return None
        return _external_hla_hint_profile(relpath, preview, include_path_signals=include_path_signals)
    if hint_id == "external_tcr_bcr":
        if respect_native_context and _host._has_iobrpy_context(relpath, "trust4"):
            return None
        return _external_tcr_bcr_hint_profile(relpath, preview, include_path_signals=include_path_signals)
    return None

def _looks_like_hla_merged(preview: str) -> bool:
    header_tokens = set(_preview_header_tokens(preview))
    has_sample_header = bool(header_tokens.intersection(_HLA_SAMPLE_HEADER_TOKENS))
    has_locus_header = bool(header_tokens.intersection(_HLA_LOCUS_HEADER_TOKENS))
    allele_matches = _host._dedupe_terms(_HLA_ALLELE_PATTERN.findall(preview), limit=6)
    if has_sample_header and has_locus_header and allele_matches:
        return True
    if has_sample_header and allele_matches and any(token.startswith("hla") for token in header_tokens):
        return True
    profile = _external_hla_hint_profile("external_hla_preview.tsv", preview, include_path_signals=False)
    return bool(
        profile
        and profile.get("result_kind_id") in {"merged_sample_level_hla_table", "hla_typing_result_table"}
        and profile.get("confidence") in {"medium", "high"}
    )

def _looks_like_spechla_result(preview: str) -> bool:
    lower = preview.lower()
    return "hla-a" in lower or "hlafinal" in lower or ("a*" in lower and "b*" in lower and "c*" in lower)

def _looks_like_trust4_output(preview: str) -> bool:
    profile = _external_tcr_bcr_hint_profile("external_tcr_bcr_preview.tsv", preview, include_path_signals=False)
    return bool(profile and profile.get("confidence") in {"medium", "high"})

_FUNCTION_CONTENT_CHECKERS: Dict[str, Callable[[str], bool]] = {
    "suppa_event_psi": _looks_like_suppa_event_psi,
    "fastp_report": _looks_like_fastp_report,
    "salmon_quant": _looks_like_salmon_quant,
    "star_reads_per_gene": _looks_like_star_reads_per_gene,
    "featurecounts_matrix": _looks_like_featurecounts_matrix,
    "count_matrix": _looks_like_count_matrix,
    "expression_matrix": _looks_like_expression_matrix,
    "signature_scoring": _looks_like_signature_scoring,
    "cibersort_output": _looks_like_cibersort_output,
    "ips_output": _looks_like_ips_output,
    "estimate_output": _looks_like_estimate_output,
    "mcpcounter_output": _looks_like_mcpcounter_output,
    "quantiseq_output": _looks_like_quantiseq_output,
    "epic_output": _looks_like_epic_output,
    "bayesprism_output": _looks_like_bayesprism_output,
    "ligand_receptor_output": _looks_like_ligand_receptor_output,
    "clustering_output": _looks_like_clustering_output,
    "nmf_clusters": _looks_like_clustering_output,
    "hla_merged": _looks_like_hla_merged,
    "spechla_output": _looks_like_spechla_result,
    "trust4_output": _looks_like_trust4_output,
}
