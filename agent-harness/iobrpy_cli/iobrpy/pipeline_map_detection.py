"""Function detection and wrapper aggregation.

Runtime hooks stay on the original module to preserve its public integration API.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Callable, Dict, Iterable, List, Optional, Set, Tuple

from . import pipeline_map as _host


def _has_iobrpy_context(relpath: str, family: str) -> bool:
    lower = relpath.lower()
    parts = set(_host._path_parts_lower(relpath))
    if family == "tme_profile":
        return (
            bool(parts.intersection({"01-signatures", "02-tme", "03-lr_cal", "04-signatures", "05-tme", "06-lr_cal"}))
            or _host._path_has_part_tokens(relpath, "tme", "profile")
            or "tme_profile_output" in lower
            or _host._path_has_part_token(relpath, "runall")
        )
    if family == "hla":
        return (
            _host._path_has_part_token(relpath, "hla", "spechla", "extracthlaread", "hla_typing")
            or "iobrpy" in lower
            or "hla_result_merged" in lower
            or "hlafinal.type" in lower
        )
    if family == "trust4":
        if any(token in lower for token in ("mixcr", "immunarch", "immunearch")):
            return False
        return any(
            token in lower
            for token in (
                "07-tcrbcr",
                "tcrbcr",
                "trust4",
                "trust_",
                "cdr3.out",
            )
        ) or bool(parts.intersection({"07-tcrbcr", "tcrbcr", "trust4"}))
    if family == "clustering":
        return any(
            token in lower
            for token in (
                "tme_cluster",
                "cluster_assignments",
                "top_features_per_cluster",
                "nmf",
                "iobrpy",
            )
        ) or bool(parts.intersection({"tme_cluster", "nmf", "iobrpy"}))
    return False

def _dedupe_matches(matches: Iterable[str], *, limit: int = 5) -> List[str]:
    return sorted(dict.fromkeys(matches))[:limit]

def _function_status_label(status: str) -> str:
    return {
        "not_detected": "Not detected",
        "reusable_result": "Reusable result detected",
        "likely_iobrpy_result": "Likely iobrpy result",
        "confirmed_by_content": "Confirmed by content",
    }.get(status, status.replace("_", " ").title())

def _function_status_label_zh(status: str) -> str:
    return {
        "not_detected": "未检测到",
        "reusable_result": "检测到可复用结果",
        "likely_iobrpy_result": "疑似已有 IOBRpy 结果",
        "confirmed_by_content": "已通过内容确认",
    }.get(status, status.replace("_", " ").title())

def _merge_function_status(*statuses: str) -> str:
    ranked = [status for status in statuses if status]
    if not ranked:
        return "not_detected"
    return max(ranked, key=lambda item: _host._FUNCTION_STATUS_ORDER.get(item, -1))

def _default_function_note(spec: Dict[str, Any]) -> str:
    if spec.get("policy") == "reusable":
        return "This command is treated as reusable when compatible upstream quantification or TPM results are present, even if they were produced outside iobrpy."
    return "Content confirms a compatible result structure, not that a particular command was executed. Names and directory context are supporting clues."

def _function_stage_matches(detections: Iterable[Dict[str, Any]]) -> Dict[str, List[str]]:
    stage_matches: Dict[str, List[str]] = {}
    for detection in detections:
        if detection.get("status") == "not_detected":
            continue
        evidence = detection.get("evidence", [])
        for stage_id in detection.get("stage_ids", []):
            stage_matches.setdefault(stage_id, [])
            for match in evidence:
                if match not in stage_matches[stage_id]:
                    stage_matches[stage_id].append(match)
    for stage_id, matches in list(stage_matches.items()):
        stage_matches[stage_id] = _dedupe_matches(matches)
    return stage_matches

def _function_detection_payload(
    spec: Dict[str, Any],
    *,
    status: str,
    evidence: List[str],
    matched_by_name: List[str],
    matched_by_content: List[str],
) -> Dict[str, Any]:
    return {
        "id": spec["id"],
        "label": spec["label"],
        "status": status,
        "status_label": _function_status_label(status),
        "status_label_zh": _function_status_label_zh(status),
        "policy": spec.get("policy", "iobrpy"),
        "stage_ids": spec.get("stage_ids", []),
        "matched_by_name": matched_by_name,
        "matched_by_content": matched_by_content,
        "execution_provenance": "not_established_by_result_content",
        "evidence": evidence,
        "note": spec.get("note", _default_function_note(spec)),
    }

def _collect_function_name_matches(
    entries: Iterable[str],
    spec: Dict[str, Any],
    *,
    ignore_context: bool = False,
    entry_matcher: Optional[Any] = None,
) -> List[str]:
    name_context = None if ignore_context else spec.get("name_context")
    native_filenames = {name.lower() for name in spec.get("native_filenames", [])}
    matcher = entry_matcher or _host._build_entry_matcher(entries)

    def in_context(path: str) -> bool:
        return Path(path).name.lower() in native_filenames or _has_iobrpy_context(path, name_context)

    matches = matcher.collect(spec.get("patterns", []), accept=in_context if name_context else None)
    return _dedupe_matches(matches)

def _collect_function_content_matches(
    preview_texts: Dict[str, str],
    spec: Dict[str, Any],
    *,
    ignore_context: bool = False,
    limit: Optional[int] = 5,
) -> List[str]:
    checker_name = spec.get("content_checker")
    if not checker_name:
        return []
    checker = _host._FUNCTION_CONTENT_CHECKERS[checker_name]
    matches: List[str] = []
    for relpath, preview in preview_texts.items():
        if checker_name in {"signature_scoring", "ligand_receptor_output", "cibersort_output", "ips_output",
                            "estimate_output", "mcpcounter_output", "quantiseq_output", "epic_output", "bayesprism_output"}:
            if not _host._has_numeric_table_data(preview):
                continue
        path_independent = _path_independent_content_match(spec, preview)
        content_context = None if ignore_context else spec.get("content_context")
        allow_content_without_context = bool(spec.get("allow_content_without_context"))
        native_filenames = {name.lower() for name in spec.get("native_filenames", [])}
        if content_context and not path_independent and not (
            allow_content_without_context
            or _has_iobrpy_context(relpath, content_context)
            or Path(relpath).name.lower() in native_filenames
        ):
            continue
        content_path_exact_parts = spec.get("content_path_exact_parts", [])
        if content_path_exact_parts and not path_independent and not _host._path_has_exact_part(relpath, *content_path_exact_parts):
            continue
        content_path_keywords = spec.get("content_path_keywords", [])
        if content_path_keywords and not path_independent and not _host._path_has_keyword(relpath, content_path_keywords):
            continue
        if spec["id"] in {"prepare_salmon", "count2tpm"} and not _host._looks_like_tpm_like_expression_matrix(preview):
            continue
        if not checker(preview):
            continue
        matches.append(relpath)
    return matches if limit is None else _dedupe_matches(matches, limit=limit)

def _path_independent_content_match(spec: Dict[str, Any], preview: str) -> bool:
    checker_name = spec.get("content_checker", "")
    if checker_name in {"suppa_event_psi", "fastp_report", "salmon_quant", "star_reads_per_gene",
                        "signature_scoring", "ligand_receptor_output"}:
        return _host._FUNCTION_CONTENT_CHECKERS[checker_name](preview)
    method_id = _host._canonical_deconvolution_method_id(spec["id"])
    method_specs = {item["id"]: item for item in _host._DECONVOLUTION_METHOD_SPECS}
    if method_id not in method_specs:
        return False
    encoded_methods = _host._infer_deconvolution_method_ids_from_columns(_host._preview_feature_columns(preview))
    if encoded_methods:
        return method_id in encoded_methods
    # Unsuffixed cell labels plus fit metrics also occur in third-party tables.
    if method_id == "cibersort":
        return False
    candidates = [
        item["id"] for item in _host._FUNCTION_DETECTION_SPECS
        if _host._canonical_deconvolution_method_id(item["id"]) in method_specs
        and _host._FUNCTION_CONTENT_CHECKERS[item["content_checker"]](preview)
    ]
    return candidates == [spec["id"]]


def _unresolved_content_candidates(preview_texts: Dict[str, str], root: Path) -> List[Dict[str, Any]]:
    candidates: List[Dict[str, Any]] = []
    for path, preview in preview_texts.items():
        if _host._suppa_psi_kind(preview):
            continue
        if _host._looks_like_expression_matrix(preview):
            rows = _host._preview_table_rows(preview, limit=4)[1:]
            transcript_ids = rows and all(row and row[0].startswith("ENST") for row in rows)
            candidates.append({"kind": "transcript_expression_matrix" if transcript_ids else "gene_expression_matrix",
                               "evidence": [path], "requires_confirmation": ["expression units", "processing history"],
                               "note": "Numeric expression alone does not establish TPM/count units or which preprocessing command ran."})
        elif _host._looks_like_clustering_output(preview):
            candidates.append({"kind": "clustering_result", "evidence": [path],
                               "candidate_functions": ["tme_cluster", "nmf"],
                               "note": "Cluster assignments were found; the algorithm cannot be established from this table alone."})
        elif _host._has_numeric_table_data(preview):
            method_candidates = [
                spec["id"] for spec in _host._FUNCTION_DETECTION_SPECS
                if spec.get("content_checker") in {"cibersort_output", "ips_output", "estimate_output", "mcpcounter_output", "quantiseq_output", "epic_output", "bayesprism_output"}
                and _host._FUNCTION_CONTENT_CHECKERS[spec["content_checker"]](preview)
            ]
            if len(method_candidates) > 1 and not _host._infer_deconvolution_method_ids_from_columns(_host._preview_feature_columns(preview)):
                candidates.append({"kind": "ambiguous_deconvolution_result", "evidence": [path],
                                   "candidate_functions": method_candidates,
                                   "note": "Shared cell labels match multiple methods; confirm the method or its provenance before reuse."})
        if len(candidates) >= 12:
            break
    base = root.parent if root.is_file() else root
    for candidate in candidates:
        candidate["evidence_display_paths"] = [str((base / path).resolve()) for path in candidate["evidence"]]
    return candidates


def _detect_generic_stage_content_matches(preview_texts: Dict[str, str]) -> Dict[str, List[str]]:
    matches: Dict[str, List[str]] = {}
    excluded_tpm_keywords = (
        "signature",
        "ssgsea",
        "score",
        "cibersort",
        "estimate",
        "mcpcounter",
        "quantiseq",
        "epic",
        "ips",
        "bayesprism",
        "ligand",
        "receptor",
        "hla",
        "trust4",
        "tcr",
        "bcr",
        "cluster",
        "nmf",
    )

    for relpath, preview in preview_texts.items():
        lower = relpath.lower()
        if _host._suppa_psi_kind(preview) == "isoform":
            matches.setdefault("suppa_isoform_psi", []).append(relpath)
        if Path(lower).name in {"transcript_tpm.tsv", "transcript_tpm.tsv.gz"}:
            continue
        if _host._looks_like_count_matrix(preview) and _host._path_has_keyword(
            relpath,
            ("readspergene", "featurecount", "featurecounts", "star", "star_count", "star.count"),
        ):
            matches.setdefault("star_merge", []).append(relpath)

        if not _host._looks_like_tpm_like_expression_matrix(preview):
            continue
        if any(keyword in lower for keyword in excluded_tpm_keywords):
            continue
        if "count" in lower and "tpm" not in lower:
            continue
        if (
            "03-tpm" in lower
            or "03_tpm" in lower
            or "tpm" in lower
            or ("expression" in lower and "matrix" in lower)
            or ("expr" in lower and "matrix" in lower)
        ):
            matches.setdefault("tpm_matrix", []).append(relpath)

    return {stage_id: _dedupe_matches(stage_matches) for stage_id, stage_matches in matches.items()}

def _external_hint_content_matches(
    preview_texts: Dict[str, str],
    hint_id: str,
) -> List[str]:
    matches: List[str] = []
    for relpath, preview in preview_texts.items():
        profile = _host._external_hint_profile(
            relpath,
            preview,
            hint_id,
            include_path_signals=False,
            respect_native_context=False,
        )
        if profile and profile.get("confidence") == "low":
            continue
        if profile:
            matches.append(relpath)
    return _dedupe_matches(matches)

def _looks_like_external_tcr_bcr_result_path(relpath: str) -> bool:
    lower = relpath.lower()
    name = Path(relpath.rstrip("/")).name.lower()
    if relpath.endswith("/") or _has_iobrpy_context(relpath, "trust4"):
        return False
    return any(
        token in lower
        for token in (
            "mixcr",
            "immunarch",
            "immunearch",
            "clonotype",
            "clonotypes",
            ".clones_",
            "airr",
            "cdr3",
            "vdj",
            "rearrangement",
            "align.report.json",
        )
    ) or name.endswith((".align.report.json", "_airr.tsv", "_report.tsv"))

def _external_hint_match_rank(
    relpath: str,
    hint_id: str,
    preview_texts: Optional[Dict[str, str]] = None,
) -> int:
    preview_texts = preview_texts or {}
    preview = preview_texts.get(relpath, "")
    profile = _host._external_hint_profile(
        relpath,
        preview,
        hint_id,
        respect_native_context=True,
    )
    rank = 0
    if profile:
        rank = _host._EXTERNAL_HINT_CONFIDENCE_RANK.get(str(profile.get("confidence", "low")), 0)

    if hint_id == "external_hla":
        if rank == 0 and preview.strip():
            path_profile = _host._external_hint_profile(
                relpath,
                preview,
                hint_id,
                respect_native_context=False,
            )
            if path_profile:
                rank = _host._EXTERNAL_HINT_CONFIDENCE_RANK.get(str(path_profile.get("confidence", "low")), 0)
        if _host._looks_like_hla_per_sample_result_path(relpath) or Path(relpath.rstrip("/")).name.lower().endswith(".task.complete"):
            rank = max(rank, 2)
        return rank

    if hint_id == "external_tcr_bcr":
        if _looks_like_external_tcr_bcr_result_path(relpath):
            rank = max(rank, 2)
        return rank

    return rank

def _filter_external_hint_matches(
    matches: List[str],
    hint_id: str,
    preview_texts: Optional[Dict[str, str]] = None,
) -> List[str]:
    preview_texts = preview_texts or {}
    deduped = _dedupe_matches(matches, limit=32)
    ranked = [
        (match, _external_hint_match_rank(match, hint_id, preview_texts))
        for match in deduped
    ]
    has_content_or_specific_evidence = any(rank >= 2 for _, rank in ranked)
    kept = [
        match
        for match, rank in ranked
        if rank > 0
        and not (
            has_content_or_specific_evidence
            and rank == 1
            and not Path(match.rstrip("/")).suffixes
            and not preview_texts.get(match, "").strip()
        )
    ]
    if not kept:
        return []

    pruned: List[str] = []
    normalized_kept = [item.rstrip("/\\") for item in kept]
    for match in kept:
        normalized = match.rstrip("/\\")
        if any(other != normalized and other.startswith(f"{normalized}/") for other in normalized_kept):
            continue
        pruned.append(match)
    return _dedupe_matches(pruned, limit=16)

def _has_native_hla_result_evidence(
    entries: Iterable[str],
    preview_texts: Optional[Dict[str, str]] = None,
) -> bool:
    preview_texts = preview_texts or {}
    merged_filenames = {"hla_result_merged.txt", "hla_result_merged.tsv", "hla_result_merged.csv"}
    for relpath in entries:
        name = Path(relpath.rstrip("/")).name.lower()
        if name in merged_filenames:
            return True
        if name == "hlafinal.type.txt" and _host._path_has_part_token(relpath, "spechla"):
            return True
        if name.endswith(".spechla.done"):
            return True
        preview = preview_texts.get(relpath, "")
        if (
            preview
            and _host._looks_like_hla_merged(preview)
            and ("merged" in name or "cohort" in name)
            and _has_iobrpy_context(relpath, "hla")
        ):
            return True
    return False

def _resolve_function_status(
    spec: Dict[str, Any],
    *,
    matched_by_name: List[str],
    matched_by_content: List[str],
) -> str:
    if matched_by_content:
        return "confirmed_by_content"
    if matched_by_name:
        if spec.get("require_content_match"):
            return "not_detected"
        if spec.get("policy") == "reusable":
            return "reusable_result"
        return "likely_iobrpy_result"
    return "not_detected"

_RUNALL_DIRS = {"01-qc", "02-salmon", "02-star", "03-tpm", "04-signatures", "05-tme", "06-lr-cal", "07-tcrbcr"}
_PROFILE_DIRS = {"01-signatures", "02-tme", "03-lr-cal"}


def _layout_location(entry: str) -> Tuple[str, str, str]:
    parts = entry.split("/")
    for i in range(len(parts) - 1, -1, -1):
        stage = parts[i].lower().replace("_", "-")
        if stage in _RUNALL_DIRS or stage in _PROFILE_DIRS:
            return "/".join(parts[:i]), stage, "/".join(parts[:i + 1])
    return "/".join(parts[:-1]), "", ""


def _aggregate_wrapper_detections(
    entries: Iterable[str],
    detections: Dict[str, Dict[str, Any]],
    *,
    content_paths: Optional[Dict[str, List[str]]] = None,
) -> List[Dict[str, Any]]:
    entries = list(entries)
    aggregated: List[Dict[str, Any]] = []

    def evidence_for(function_id: str) -> List[str]:
        item = detections.get(function_id, {})
        return (content_paths or {}).get(function_id) or item.get("matched_by_content") or item.get("evidence", [])

    def _merge_status(*statuses: str) -> str:
        ranked = [status for status in statuses if status]
        if not ranked:
            return "not_detected"
        return max(ranked, key=lambda item: _host._FUNCTION_STATUS_ORDER.get(item, -1))

    def _is_merged_deconvolution_name(entry: str) -> bool:
        filename = Path(entry).name.lower()
        return "deconvo_merged" in filename and _host._looks_like_delimited_result_name(filename)

    runall_spec = next(spec for spec in _host._FUNCTION_DETECTION_SPECS if spec["id"] == "runall")
    # Count distinct sibling stages before limiting the evidence for display.
    layouts: Dict[str, Dict[str, str]] = {}
    verified_roots: Set[str] = set()
    for key, detection in detections.items():
        for path in (content_paths or {}).get(key, detection.get("matched_by_content", [])):
            parent, stage, _ = _layout_location(path)
            if stage in _RUNALL_DIRS:
                verified_roots.add(parent)
    for entry in entries:
        parent, stage, stage_dir = _layout_location(entry)
        if stage not in _RUNALL_DIRS:
            continue
        layouts.setdefault(parent, {})[stage] = stage_dir

    runall_status = "not_detected"
    runall_matches: List[str] = []
    for parent, stages in sorted(layouts.items()):
        if parent not in verified_roots or not stages.keys() & {"02-salmon", "02-star"}:
            continue
        if {"01-qc", "03-tpm"} <= stages.keys() and stages.keys() & {"04-signatures", "05-tme", "06-lr-cal"}:
            runall_status = "confirmed_by_content"
            runall_matches = sorted(stages.values())
            break
        if len(stages) >= 3 and not runall_matches:
            runall_status = "likely_iobrpy_result"
            runall_matches = sorted(stages.values())
    aggregated.append(
        _function_detection_payload(
            runall_spec,
            status=runall_status,
            evidence=_dedupe_matches(runall_matches),
            matched_by_name=_dedupe_matches(runall_matches),
            matched_by_content=_dedupe_matches(runall_matches if runall_status == "confirmed_by_content" else []),
        )
    )

    tme_profile_spec = next(spec for spec in _host._FUNCTION_DETECTION_SPECS if spec["id"] == "tme_profile")
    tme_matches: List[str] = []
    legacy_sig_matches = [
        entry
        for entry in entries
        if entry.lower().endswith(".rdata")
        and "signature-score" in entry.lower()
    ]
    legacy_tme_bundle_matches = [
        entry
        for entry in entries
        if (
            entry.lower().endswith("pdata.rdata")
            or "count2tpm-symbol.rdata" in entry.lower()
            or _is_merged_deconvolution_name(entry)
        )
    ]
    legacy_lr_matches = [
        entry
        for entry in entries
        if (
            _host._path_has_exact_part(entry, "03-lr_cal", "06-lr_cal")
            or _host._path_has_part_tokens(entry, "lr", "cal")
            or _host._path_has_part_token(entry, "ligand", "receptor")
        )
        and any(entry.lower().endswith(suffix) for suffix in (".csv", ".tsv", ".txt", ".rdata", ".rds"))
    ]
    families: Dict[str, Dict[str, List[str]]] = {}
    profile_stages: Dict[str, Set[str]] = {}

    def record(family: str, entry: str) -> None:
        parent, stage, _ = _layout_location(entry)
        families.setdefault(parent, {}).setdefault(family, []).append(entry)
        profile_stages.setdefault(parent, set()).add(stage)

    for function_id in ("calculate_sig_score", "LR_cal", *_host._WRAPPER_DEFAULT_DECONVOLUTION_IDS):
        family = function_id if function_id in {"calculate_sig_score", "LR_cal"} else "deconvolution"
        for entry in evidence_for(function_id):
            record(family, entry)
    for entry in entries:
        if _is_merged_deconvolution_name(entry):
            record("deconvolution", entry)

    tme_status = "not_detected"
    for parent, grouped in sorted(families.items()):
        if len(grouped) < 2:
            continue
        confirmed = len(grouped) == 3 and {"01-signatures", "02-tme"} <= profile_stages[parent]
        if confirmed or not tme_matches:
            tme_status = "confirmed_by_content" if confirmed else "likely_iobrpy_result"
            tme_matches = _dedupe_matches(
                (path for paths in grouped.values() for path in paths), limit=20
            )
        if confirmed:
            break
    if not tme_matches and legacy_sig_matches and (legacy_tme_bundle_matches or legacy_lr_matches):
        tme_status = "likely_iobrpy_result"
        tme_matches = _dedupe_matches(legacy_sig_matches + legacy_tme_bundle_matches + legacy_lr_matches, limit=20)
    aggregated.append(
        _function_detection_payload(
            tme_profile_spec,
            status=tme_status,
            evidence=tme_matches,
            matched_by_name=tme_matches if tme_status != "not_detected" else [],
            matched_by_content=tme_matches if tme_status == "confirmed_by_content" else [],
        )
    )

    log2_spec = next(spec for spec in _host._FUNCTION_DETECTION_SPECS if spec["id"] == "log2_eset")
    log2_existing = detections.get("log2_eset", {})
    log2_matches: List[str] = []
    tpm_outputs = [
        entry
        for entry in entries
        if Path(entry).name.lower() == "tpm_matrix.csv"
        and ("03-tpm/" in entry.lower() or entry.lower().startswith("03-tpm"))
    ]
    prepared_dirs = {
        Path(entry).parent for method in ("prepare_salmon", "count2tpm")
        for entry in evidence_for(method)
    }
    log2_matches.extend(entry for entry in tpm_outputs if Path(entry).parent in prepared_dirs)
    log2_name_matches = _dedupe_matches(log2_existing.get("matched_by_name", []) + log2_matches)
    log2_content_matches = _dedupe_matches(log2_existing.get("matched_by_content", []))
    log2_status = _merge_status(
        log2_existing.get("status", "not_detected"),
        "likely_iobrpy_result" if log2_matches else "not_detected",
    )
    aggregated.append(
        _function_detection_payload(
            log2_spec,
            status=log2_status,
            evidence=_dedupe_matches(log2_name_matches + log2_content_matches),
            matched_by_name=log2_name_matches,
            matched_by_content=log2_content_matches,
        )
    )

    mouse2human_spec = next(spec for spec in _host._FUNCTION_DETECTION_SPECS if spec["id"] == "mouse2human")
    mouse2human_existing = detections.get("mouse2human", {})
    mouse2human_eset_detection = detections.get("mouse2human_eset", {})
    mouse2human_name_matches = _dedupe_matches(
        mouse2human_existing.get("matched_by_name", []) + mouse2human_eset_detection.get("matched_by_name", [])
    )
    mouse2human_content_matches = _dedupe_matches(
        mouse2human_existing.get("matched_by_content", []) + mouse2human_eset_detection.get("matched_by_content", [])
    )
    mouse2human_status = _merge_status(
        mouse2human_existing.get("status", "not_detected"),
        mouse2human_eset_detection.get("status", "not_detected"),
    )
    aggregated.append(
        _function_detection_payload(
            mouse2human_spec,
            status=mouse2human_status,
            evidence=_dedupe_matches(mouse2human_name_matches + mouse2human_content_matches),
            matched_by_name=mouse2human_name_matches,
            matched_by_content=mouse2human_content_matches,
        )
    )
    return aggregated

def _detect_content_signatures(
    root: Path,
    entries: Iterable[str],
    *,
    priority_patterns: Optional[Iterable[str]] = None,
    max_preview_files: Optional[int] = None,
    entry_matcher: Optional[Any] = None,
    file_entries: Optional[Iterable[str]] = None,
) -> Dict[str, Any]:
    stage_matches: Dict[str, List[str]] = {}
    method_matches: Dict[str, List[str]] = {}
    method_labels = {spec["id"]: spec["label"] for spec in _host._DECONVOLUTION_METHOD_SPECS}
    preview_texts: Dict[str, str] = {}
    preview_files = 0
    normalized_priority_patterns = list(priority_patterns or [])
    single_file = root.is_file()

    for relpath in entries if file_entries is None else file_entries:
        if not _host._is_text_like_result(relpath):
            continue
        absolute = root if single_file and root.name == relpath else root / relpath
        if file_entries is None and not absolute.is_file():
            continue
        path_matches = bool(normalized_priority_patterns and _host._matches_any_pattern(relpath, normalized_priority_patterns))
        force_preview = _host._should_force_preview_result(relpath)
        if max_preview_files is not None and preview_files >= max_preview_files and not path_matches and not force_preview:
            header_preview = _host._read_text_preview(absolute, max_chars=4096)
            if len(header_preview.strip()) < 5:
                continue
            if not any(checker(header_preview) for checker in _host._FUNCTION_CONTENT_CHECKERS.values()) and not _host._suppa_psi_kind(header_preview):
                continue
        preview = _host._read_text_preview(absolute)
        if len(preview.strip()) >= 5:
            preview_texts[relpath] = preview
            if not path_matches and not force_preview:
                preview_files += 1

    for stage_id, matches in _detect_generic_stage_content_matches(preview_texts).items():
        for match in matches:
            stage_matches.setdefault(stage_id, [])
            if match not in stage_matches[stage_id]:
                stage_matches[stage_id].append(match)

    function_detections: List[Dict[str, Any]] = []
    detections_by_id: Dict[str, Dict[str, Any]] = {}
    content_paths: Dict[str, List[str]] = {}
    for spec in _host._FUNCTION_DETECTION_SPECS:
        if spec["id"] in {"runall", "tme_profile"}:
            continue
        matched_by_name = _collect_function_name_matches(entries, spec, entry_matcher=entry_matcher)
        # A complete bundle may occur after the first five per-method hits.
        content_paths[spec["id"]] = _collect_function_content_matches(preview_texts, spec, limit=None)
        matched_by_content = _dedupe_matches(content_paths[spec["id"]])
        status = _resolve_function_status(
            spec,
            matched_by_name=matched_by_name,
            matched_by_content=matched_by_content,
        )
        evidence = _dedupe_matches(matched_by_name + matched_by_content)
        if status == "not_detected" and spec.get("require_content_match"):
            evidence = []
        detection = _function_detection_payload(
            spec,
            status=status,
            evidence=evidence,
            matched_by_name=matched_by_name,
            matched_by_content=matched_by_content,
        )
        function_detections.append(detection)
        detections_by_id[spec["id"]] = detection

    function_detections.extend(_aggregate_wrapper_detections(entries, detections_by_id, content_paths=content_paths))
    detections_by_id = {item["id"]: item for item in function_detections}
    spec_index = {spec["id"]: spec for spec in _host._FUNCTION_DETECTION_SPECS}
    for method_id, merged_matches in _host._collect_merged_deconvolution_method_matches(preview_texts).items():
        function_id = _host._DECONVOLUTION_FUNCTION_ID_BY_CANONICAL.get(method_id, method_id)
        spec = spec_index.get(function_id)
        if spec is None:
            continue
        existing = detections_by_id.get(function_id, _host._empty_function_detection(spec))
        merged_detection = _function_detection_payload(
            spec,
            status="confirmed_by_content",
            evidence=merged_matches,
            matched_by_name=[],
            matched_by_content=merged_matches,
        )
        detections_by_id[function_id] = _host._build_function_detection_from_sources(
            spec,
            existing,
            merged_detection,
        )
    function_detections = [
        detections_by_id[spec["id"]]
        for spec in _host._FUNCTION_DETECTION_SPECS
        if spec["id"] in detections_by_id
    ]
    detections_by_id = {item["id"]: item for item in function_detections}

    for detection in function_detections:
        if detection["status"] == "not_detected":
            continue
        if detection.get("id") in {"runall", "tme_profile"}:
            continue
        has_confirmed_content = bool(detection.get("matched_by_content"))
        for stage_id in detection.get("stage_ids", []):
            if stage_id in _host._STRICT_IOBRPY_STAGE_IDS and not has_confirmed_content:
                continue
            stage_matches.setdefault(stage_id, [])
            evidence_paths = (
                detection.get("matched_by_content", [])
                if stage_id in _host._STRICT_IOBRPY_STAGE_IDS
                else detection.get("evidence", [])
            )
            for evidence in evidence_paths:
                if evidence not in stage_matches[stage_id]:
                    stage_matches[stage_id].append(evidence)

    for method_spec in _host._DECONVOLUTION_METHOD_SPECS:
        detection = detections_by_id.get(_host._DECONVOLUTION_FUNCTION_ID_BY_CANONICAL.get(method_spec["id"], method_spec["id"]), {})
        status = detection.get("status")
        has_confirmed_content = bool(detection.get("matched_by_content"))
        if status and status != "not_detected" and has_confirmed_content:
            method_matches[method_spec["id"]] = detection.get("evidence", [])
            if method_spec["id"] not in _host._WRAPPER_DEFAULT_DECONVOLUTION_ID_SET:
                continue
            for evidence in detection.get("evidence", []):
                stage_matches.setdefault("deconvolution", [])
                if evidence not in stage_matches["deconvolution"]:
                    stage_matches["deconvolution"].append(evidence)

    for stage_id, matches in list(stage_matches.items()):
        stage_matches[stage_id] = _dedupe_matches(matches)
    for method_id, matches in list(method_matches.items()):
        method_matches[method_id] = _dedupe_matches(matches)

    default_method_specs = [
        spec for spec in _host._DECONVOLUTION_METHOD_SPECS if spec["id"] in _host._WRAPPER_DEFAULT_DECONVOLUTION_ID_SET
    ]
    optional_method_specs = [
        spec for spec in _host._DECONVOLUTION_METHOD_SPECS if spec["id"] not in _host._WRAPPER_DEFAULT_DECONVOLUTION_ID_SET
    ]
    detected_method_ids = [spec["id"] for spec in _host._DECONVOLUTION_METHOD_SPECS if spec["id"] in method_matches]
    missing_method_ids = [spec["id"] for spec in _host._DECONVOLUTION_METHOD_SPECS if spec["id"] not in method_matches]
    default_detected_method_ids = [spec["id"] for spec in default_method_specs if spec["id"] in method_matches]
    default_missing_method_ids = [spec["id"] for spec in default_method_specs if spec["id"] not in method_matches]
    optional_detected_method_ids = [spec["id"] for spec in optional_method_specs if spec["id"] in method_matches]
    optional_missing_method_ids = [spec["id"] for spec in optional_method_specs if spec["id"] not in method_matches]
    reusable_function_ids = [
        item["id"]
        for item in function_detections
        if item["status"] == "reusable_result"
    ]
    likely_iobrpy_function_ids = [
        item["id"]
        for item in function_detections
        if item["status"] == "likely_iobrpy_result"
    ]
    content_verified_function_ids = [
        item["id"]
        for item in function_detections
        if item["status"] == "confirmed_by_content"
    ]

    stage_parents = set()
    for paths in content_paths.values():
        for path in paths:
            parent, stage, _ = _layout_location(path)
            if stage:
                stage_parents.add(parent or ".")
    return {
        "stage_parents": sorted(stage_parents),
        "stage_matches": stage_matches,
        "unresolved_result_candidates": _unresolved_content_candidates(preview_texts, root),
        "content_verified_stage_ids": sorted(
            {
                stage_id
                for item in function_detections
                if item["status"] == "confirmed_by_content"
                for stage_id in item.get("stage_ids", [])
            }
            | ({"suppa_isoform_psi"} if stage_matches.get("suppa_isoform_psi") else set())
        ),
        "function_detections": function_detections,
        "detected_function_ids": [item["id"] for item in function_detections if item["status"] != "not_detected"],
        "reusable_function_ids": reusable_function_ids,
        "likely_iobrpy_function_ids": likely_iobrpy_function_ids,
        "content_verified_function_ids": content_verified_function_ids,
        "deconvolution_methods": {
            "total_supported": len(_host._DECONVOLUTION_METHOD_SPECS),
            "total_available": len(_host._DECONVOLUTION_METHOD_SPECS),
            "default_bundle_total": len(default_method_specs),
            "detected_ids": detected_method_ids,
            "detected_labels": [method_labels[item] for item in detected_method_ids],
            "detected_count": len(detected_method_ids),
            "missing_ids": missing_method_ids,
            "missing_labels": [method_labels[item] for item in missing_method_ids],
            "default_bundle_ids": list(_host._WRAPPER_DEFAULT_DECONVOLUTION_IDS),
            "default_bundle_detected_ids": default_detected_method_ids,
            "default_bundle_detected_labels": [method_labels[item] for item in default_detected_method_ids],
            "default_bundle_detected_count": len(default_detected_method_ids),
            "default_bundle_missing_ids": default_missing_method_ids,
            "default_bundle_missing_labels": [method_labels[item] for item in default_missing_method_ids],
            "optional_ids": [spec["id"] for spec in optional_method_specs],
            "optional_labels": [spec["label"] for spec in optional_method_specs],
            "optional_detected_ids": optional_detected_method_ids,
            "optional_detected_labels": [method_labels[item] for item in optional_detected_method_ids],
            "optional_missing_ids": optional_missing_method_ids,
            "optional_missing_labels": [method_labels[item] for item in optional_missing_method_ids],
            "evidence": method_matches,
        },
        "preview_texts": preview_texts,
        "preview_file_count": len(preview_texts),
        "preview_file_limit": max_preview_files,
    }
