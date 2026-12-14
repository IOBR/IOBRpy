"""
Pipeline stage mapping helpers for agent-facing directory introspection.
"""

from __future__ import annotations

import fnmatch
import gzip
import json
import os
import pickle
import re
from collections import deque
from functools import lru_cache
from importlib.resources import files
from pathlib import Path
from typing import Any, Callable, Dict, Iterable, List, Optional, Set, Tuple

from .pipeline_map_render import (
    _agent_rendering_hints_payload,
    _enrich_workflow_checklist_payload,
    _filter_item_specific_evidence,
    _helper_or_nonresult_file,
    _looks_like_raw_fastq_path,
    _recommended_deep_focus_roots,
    _scan_checklist_display_hints,
    _scan_limit_messages,
    _terminal_stage_map,
    format_pipeline_map_report,
)
from .pipeline_map_scenario import (
    _classify_scenario,
    _next_nodes,
    _recommended_action,
    _roadmap_progress_text,
    _scenario_payload,
)
from .pipeline_map_scan import (
    _DEFAULT_MAP_MAX_DEPTH,
    _DEFAULT_MAP_MAX_ENTRIES,
    _QUICK_MIN_MAX_DEPTH,
    _QUICK_MIN_MAX_ENTRIES,
    _build_entry_matcher,
    _collect_stage_matches,
    _is_hla_intermediate_read_path,
    _matches_any_pattern,
    _normalize_pattern,
    _normalize_relpath,
    _normalize_token,
    _path_has_exact_part,
    _path_has_keyword,
    _path_has_part_token,
    _path_has_part_tokens,
    _path_parts_lower,
    _part_tokens,
    _scan_path_entries,
    _suggest_initial_scan_limits,
)


_STAGE_DISPLAY_ORDER = [
    "raw_fastq",
    "fastq_qc",
    "salmon_quant",
    "salmon_merge",
    "prepare_salmon",
    "star_quant",
    "star_merge",
    "count2tpm",
    "tpm_matrix",
    "signature_scoring",
    "deconvolution",
    "ligand_receptor",
    "clustering",
    "trust4",
    "spechla",
    "hla_typing",
    "suppa_event_psi",
    "suppa_isoform_psi",
]


@lru_cache(maxsize=1)
def load_pipeline_map_rules() -> Dict[str, Any]:
    raw = (files("iobrpy.RAG_MCP") / "iobrpy_pipeline_map.json").read_text(encoding="utf-8")
    return json.loads(raw)


@lru_cache(maxsize=1)
def load_iobrpy_required_params() -> Dict[str, Any]:
    raw = (files("iobrpy.RAG_MCP") / "iobrpy_required_params.json").read_text(encoding="utf-8")
    return json.loads(raw)


@lru_cache(maxsize=1)
def load_agent_parameter_hints() -> Dict[str, Any]:
    try:
        raw = (files("iobrpy.RAG_MCP") / "iobrpy_agent_parameter_hints.json").read_text(encoding="utf-8")
    except FileNotFoundError:
        return {"version": 1, "commands": {}}
    return json.loads(raw)


def _closure_with_implies(stage_ids: Iterable[str], stage_index: Dict[str, Dict[str, Any]]) -> Set[str]:
    completed = set(stage_ids)
    changed = True
    while changed:
        changed = False
        for stage_id in list(completed):
            for implied in stage_index.get(stage_id, {}).get("implies", []):
                if implied in _NON_IMPLIED_STAGE_IDS:
                    continue
                if implied not in completed:
                    completed.add(implied)
                    changed = True
    return completed


def _ordered_stage_ids(stage_ids: Iterable[str]) -> List[str]:
    stage_set = set(stage_ids)
    return [stage_id for stage_id in _STAGE_DISPLAY_ORDER if stage_id in stage_set]


def _stage_copy(stage_id: str, stage_index: Dict[str, Dict[str, Any]]) -> Dict[str, str]:
    copy = dict(_STAGE_USER_COPY.get(stage_id, {}))
    stage = stage_index.get(stage_id, {})
    if "label" not in copy:
        copy["label"] = stage.get("label", stage_id.replace("_", " ").title())
    if "done_text" not in copy:
        copy["done_text"] = f"{copy['label']} has been completed"
    if "pending_text" not in copy:
        copy["pending_text"] = f"{copy['label']} has not been completed yet"
    if "description" not in copy:
        copy["description"] = copy["label"]
    if "next_text" not in copy:
        copy["next_text"] = copy["label"]
    if "label_zh" not in copy:
        copy["label_zh"] = copy["label"]
    if "done_text_zh" not in copy:
        copy["done_text_zh"] = copy["done_text"]
    if "pending_text_zh" not in copy:
        copy["pending_text_zh"] = copy["pending_text"]
    if "description_zh" not in copy:
        copy["description_zh"] = copy["description"]
    if "next_text_zh" not in copy:
        copy["next_text_zh"] = copy["next_text"]
    return copy


def _localized_copy_value(copy: Dict[str, str], key: str, language: str = "en") -> str:
    if language == "zh":
        return copy.get(f"{key}_zh", copy.get(key, ""))
    return copy.get(key, "")


def _find_latest_stage(stage_ids: Set[str]) -> Optional[str]:
    for stage_id in reversed(_STAGE_DISPLAY_ORDER):
        if stage_id in stage_ids:
            return stage_id
    return None


def _content_signature_preview_limit(
    *,
    quick: bool,
    focus: Optional[Iterable[str]] = None,
) -> Optional[int]:
    if quick:
        return _QUICK_MAX_PREVIEW_FILES
    if list(focus or []):
        return _FOCUSED_DEEP_MAX_PREVIEW_FILES
    return _FULL_MAX_PREVIEW_FILES


def _find_current_stage(stage_ids: Set[str], stage_index: Dict[str, Dict[str, Any]]) -> Optional[str]:
    primary_candidates = [stage_id for stage_id in _STAGE_DISPLAY_ORDER if stage_id in stage_ids]
    if not primary_candidates:
        return None

    mainline_groups = {"input", "salmon", "star", "core"}
    nontrivial_mainline = [
        stage_id
        for stage_id in primary_candidates
        if stage_index.get(stage_id, {}).get("group") in mainline_groups
        and stage_id not in {"raw_fastq", "fastq_qc"}
    ]
    if nontrivial_mainline:
        return nontrivial_mainline[-1]

    return primary_candidates[-1]


def _supplementary_stage_ids(
    completed: Set[str],
    stage_index: Dict[str, Dict[str, Any]],
    current_stage: Optional[str],
) -> List[str]:
    if current_stage and stage_index.get(current_stage, {}).get("group") != "immune":
        return [
            stage_id
            for stage_id in _ordered_stage_ids(completed)
            if stage_index.get(stage_id, {}).get("group") == "immune"
        ]
    return []


def _stage_summary_list(
    stage_ids: Iterable[str],
    stage_index: Dict[str, Dict[str, Any]],
    *,
    completed: bool,
) -> List[Dict[str, str]]:
    summaries: List[Dict[str, str]] = []
    for stage_id in _ordered_stage_ids(stage_ids):
        copy = _stage_copy(stage_id, stage_index)
        summaries.append(
            {
                "id": stage_id,
                "label": copy["label"],
                "text": copy["done_text"] if completed else copy["next_text"],
                "description": copy["description"],
                "label_zh": copy["label_zh"],
                "text_zh": copy["done_text_zh"] if completed else copy["next_text_zh"],
                "description_zh": copy["description_zh"],
            }
        )
    return summaries


def analyze_pipeline_path(
    path: Path,
    *,
    max_depth: int = 8,
    max_entries: int = 8000,
    quick: bool = False,
    focus: Optional[Iterable[str]] = None,
    discover_unfocused: bool = False,
) -> Dict[str, Any]:
    path = path.expanduser()
    if quick:
        if max_depth == 8:
            max_depth = max(max_depth, _QUICK_MIN_MAX_DEPTH)
        if max_entries == 8000:
            max_entries = max(max_entries, _QUICK_MIN_MAX_ENTRIES)
    if not path.exists():
        return {
            "success": False,
            "path": str(path),
            "error": f"Path does not exist: {path}",
        }

    rules = load_pipeline_map_rules()
    stage_index = {stage["id"]: stage for stage in rules.get("stages", [])}
    priority_patterns: List[str] = []
    for stage in rules.get("stages", []):
        priority_patterns.extend(stage.get("detect_any", []))
    for hint in _EXTERNAL_ANALYSIS_HINTS:
        priority_patterns.extend(hint.get("patterns", []))
    for spec in _FUNCTION_DETECTION_SPECS:
        priority_patterns.extend(spec.get("patterns", []))
    scan = _scan_path_entries(
        path,
        max_depth=max_depth,
        max_entries=max_entries,
        priority_patterns=priority_patterns,
        quick=quick,
        focus=focus,
        discover_unfocused=discover_unfocused,
    )
    entries = scan["entries"]
    entry_matcher = _build_entry_matcher(entries)
    directories = set(scan.get("directories", []))
    files_only = [entry for entry in entries if entry not in directories]
    file_matcher = _build_entry_matcher(files_only) if directories else entry_matcher

    strong_detected: Set[str] = set()
    weak_detected: Set[str] = set()
    strong_evidence: Dict[str, List[str]] = {}
    weak_evidence: Dict[str, List[str]] = {}
    path_checks = {
        "raw_fastq": _looks_like_raw_fastq_path,
        "salmon_quant": lambda path: Path(path).name.lower() == "quant.sf",
        "tpm_matrix": _looks_like_confident_tpm_path_match,
    }
    for stage in rules.get("stages", []):
        stage_id = stage["id"]
        # A directory called e.g. sample.fq.gz cannot establish a file stage.
        stage_matches = file_matcher.collect(
            stage.get("detect_any", []),
            accept=path_checks.get(stage_id),
        )
        weak_matches = entry_matcher.collect(stage.get("detect_weak", []))
        if stage_matches:
            strong_detected.add(stage_id)
            strong_evidence[stage_id] = stage_matches
        if weak_matches:
            weak_detected.add(stage_id)
            weak_evidence[stage_id] = weak_matches

    content_preview_limit = _content_signature_preview_limit(quick=quick, focus=focus)
    content_signatures = _detect_content_signatures(
        path.resolve(),
        entries,
        priority_patterns=priority_patterns if quick else None,
        max_preview_files=content_preview_limit,
        entry_matcher=file_matcher,
        file_entries=files_only,
    )
    for stage_id, matches in content_signatures.get("stage_matches", {}).items():
        strong_detected.add(stage_id)
        existing = strong_evidence.setdefault(stage_id, [])
        if stage_id in _STRICT_IOBRPY_STAGE_IDS:
            existing.clear()
        for match in matches:
            if match not in existing:
                existing.append(match)

    function_detections = content_signatures.get("function_detections", [])
    transcript_paths = {
        path for candidate in content_signatures.get("unresolved_result_candidates", [])
        if candidate.get("kind") == "transcript_expression_matrix"
        for path in candidate.get("evidence", [])
    }
    if transcript_paths and "tpm_matrix" in strong_evidence:
        strong_evidence["tpm_matrix"] = [path for path in strong_evidence["tpm_matrix"] if path not in transcript_paths]
        if not strong_evidence["tpm_matrix"]:
            strong_detected.discard("tpm_matrix")
            strong_evidence.pop("tpm_matrix")
    for stage_id in list(_STRICT_IOBRPY_STAGE_IDS):
        if stage_id in strong_detected and stage_id not in content_signatures.get("stage_matches", {}):
            strong_detected.discard(stage_id)
            strong_evidence.pop(stage_id, None)

    supported_weak = _resolve_supported_weak_stages(strong_detected, weak_detected, stage_index)
    completed = strong_detected | supported_weak
    ordered_completed = _ordered_stage_ids(completed)
    current_stage = _find_current_stage(completed, stage_index)
    current_label = _localized_copy_value(_stage_copy(current_stage, stage_index), "label") if current_stage else "Unclassified"
    current_label_zh = _localized_copy_value(_stage_copy(current_stage, stage_index), "label", "zh") if current_stage else "未分类"
    next_stage_ids = _infer_next_stage_ids(completed)
    roadmap = _roadmap_links(rules)
    stage_rows = _stage_completion_rows(rules, stage_index, strong_detected, supported_weak, completed, strong_evidence, weak_evidence)

    deconvolution_methods = _deconvolution_methods_from_function_detections(function_detections)
    missing_downstream_analysis_suggestions = _missing_downstream_analysis_suggestions(completed, deconvolution_methods)
    suggested_commands = _extend_suggested_commands(
        _infer_suggested_commands(completed, next_stage_ids),
        missing_downstream_analysis_suggestions,
    )
    suggested_command_details = _suggested_command_details(suggested_commands)
    current_confidence = _stage_confidence(current_stage, strong_detected, supported_weak, completed) if current_stage else "none"
    supplementary_stages = _supplementary_stage_ids(completed, stage_index, current_stage)
    choices = _RESUME_CHOICES if _infer_resume_recommendation(completed) else ["start_pipeline", "inspect_commands"]
    scenario_id = _classify_scenario(completed, strong_detected | supported_weak, current_stage)
    roadmap_progress = _roadmap_progress_text(
        completed,
        current_stage,
        next_stage_ids,
        ordered_stage_ids=_ordered_stage_ids,
        stage_to_node=_STAGE_TO_NODE,
    )
    detected_stage_ids = strong_detected | supported_weak
    preview_texts = content_signatures.get("preview_texts", {})
    external_analysis_hints = _detect_external_analysis_hints(entries, detected_stage_ids, preview_texts, entry_matcher=entry_matcher)
    stage_parents = content_signatures.get("stage_parents", [])
    scan["stage_parent_count"] = len(stage_parents)
    scan["stage_parents"] = stage_parents[:20]
    scan_limit_messages = _scan_limit_messages(path, scan)
    checklist_display_hints = _scan_checklist_display_hints(entries)
    scenario = _scenario_payload(
        scenario_id,
        completed_labels=_ordered_labels(completed, stage_index),
        next_labels=_ordered_labels(next_stage_ids, stage_index),
        choices=choices,
        current_stage=current_stage,
        suggested_commands=suggested_commands,
        scenario_labels=_SCENARIO_LABELS,
        choice_labels=_CHOICE_LABELS,
        next_commands=_NEXT_COMMANDS,
    )
    scenario = _enrich_scenario_with_command_details(scenario)
    recommended_action = _recommended_action(
        scenario,
        scenario.get("choice_details", []),
        choice_labels=_CHOICE_LABELS,
    )
    content_verified_stage_ids = _ordered_stage_ids(content_signatures.get("content_verified_stage_ids", []))
    detected_functions = _dedupe_matches(content_signatures.get("detected_function_ids", []), limit=len(_FUNCTION_DETECTION_SPECS))
    reusable_result_functions = _dedupe_matches(content_signatures.get("reusable_function_ids", []), limit=len(_FUNCTION_DETECTION_SPECS))
    likely_iobrpy_functions = _dedupe_matches(content_signatures.get("likely_iobrpy_function_ids", []), limit=len(_FUNCTION_DETECTION_SPECS))
    content_verified_functions = _dedupe_matches(content_signatures.get("content_verified_function_ids", []), limit=len(_FUNCTION_DETECTION_SPECS))
    workflow_checklist = _workflow_checklist(
        completed,
        strong_evidence,
        external_analysis_hints,
        deconvolution_methods,
        stage_index,
    )
    agent_fallback = _agent_fallback_payload(
        workflow_checklist,
        function_detections,
        external_analysis_hints,
        scan_limit_messages,
        likely_iobrpy_functions,
        reusable_result_functions,
    )
    roadmap_payload = {
        **roadmap,
        "current_node": _STAGE_TO_NODE.get(current_stage, "Unclassified"),
        "next_nodes": _next_nodes(next_stage_ids, _STAGE_TO_NODE),
        "completed_nodes_text": roadmap_progress["completed_text"],
        "next_nodes_text": roadmap_progress["next_text"],
        "position_summary": roadmap_progress["sentence"],
    }

    payload = {
        "success": True,
        "path": str(path),
        "path_kind": "file" if path.is_file() else "directory",
        "scan": {
            "entry_count": scan["entry_count"],
            "truncated": scan["truncated"],
            "max_depth": scan["max_depth"],
            "max_entries": scan["max_entries"],
            "entry_limit_enabled": scan.get("entry_limit_enabled", True),
            "entry_limit_hit": scan.get("entry_limit_hit", False),
            "backlog_limit_hit": scan.get("backlog_limit_hit", False),
            "unbounded_entry_scan": scan.get("unbounded_entry_scan", False),
            "truncated_reason_ids": scan.get("truncated_reason_ids", []),
            "depth_limited_dir_count": scan["depth_limited_dir_count"],
            "depth_limited_dirs": scan["depth_limited_dirs"],
            "unreadable_dir_count": scan.get("unreadable_dir_count", 0),
            "unreadable_dirs": scan.get("unreadable_dirs", []),
            "discovery_dir_count": scan.get("discovery_dir_count", 0),
            "bulk_discovery_dir_count": scan.get("bulk_discovery_dir_count", 0),
            "unprobed_dir_count": scan.get("unprobed_dir_count", 0),
            "stage_parent_count": scan["stage_parent_count"],
            "stage_parents": scan["stage_parents"],
            "strategy": scan["strategy"],
            "quick_skipped_generic_dir_count": scan["quick_skipped_generic_dir_count"],
            "sampled_bulk_stage_dir_count": scan["sampled_bulk_stage_dir_count"],
            "sampled_bulk_child_dir_count": scan["sampled_bulk_child_dir_count"],
            "sampled_bulk_file_count": scan["sampled_bulk_file_count"],
            "full_skipped_generic_dir_count": scan["full_skipped_generic_dir_count"],
            "focus_mode": scan["focus_mode"],
            "focus_roots": scan["focus_roots"],
            "explicit_focus_roots": scan["explicit_focus_roots"],
            "auto_focus_roots": scan["auto_focus_roots"],
            "promoted_focus_root_count": scan["promoted_focus_root_count"],
            "generic_deep_scan_limit": scan["generic_deep_scan_limit"],
        },
        **scan_limit_messages,
        "strong_detected_stages": _ordered_stage_ids(strong_detected),
        "supported_weak_stages": _ordered_stage_ids(supported_weak),
        "weak_hint_stages": _ordered_stage_ids(weak_detected - supported_weak - strong_detected),
        "detected_stages": _ordered_stage_ids(detected_stage_ids),
        "completed_stages": ordered_completed,
        "inferred_stages": _ordered_stage_ids(_closure_with_implies(completed, stage_index) - completed),
        "completed_stage_labels": _ordered_labels(ordered_completed, stage_index),
        "completed_stage_labels_zh": _ordered_labels(ordered_completed, stage_index, language="zh"),
        "completed_stage_summaries": _stage_summary_list(ordered_completed, stage_index, completed=True),
        "current_stage": current_stage,
        "current_label": current_label,
        "current_label_zh": current_label_zh,
        "current_stage_confidence": current_confidence,
        "supplementary_stages": supplementary_stages,
        "supplementary_stage_labels": _ordered_labels(supplementary_stages, stage_index),
        "supplementary_stage_labels_zh": _ordered_labels(supplementary_stages, stage_index, language="zh"),
        "supplementary_stage_summaries": _stage_summary_list(supplementary_stages, stage_index, completed=True),
        "next_stages": next_stage_ids,
        "next_stage_labels": _ordered_labels(next_stage_ids, stage_index),
        "next_stage_labels_zh": _ordered_labels(next_stage_ids, stage_index, language="zh"),
        "next_step_summaries": _stage_summary_list(next_stage_ids, stage_index, completed=False),
        "resume_candidates": next_stage_ids,
        "rerun_candidates": [current_stage, "runall"] if current_stage else ["runall"],
        "resume_recommended": _infer_resume_recommendation(completed),
        "rerun_recommended": not _infer_resume_recommendation(completed),
        "decision_prompt": _infer_decision_prompt(completed, next_stage_ids, current_label),
        "choices": choices,
        "suggested_commands": suggested_commands,
        "suggested_command_details": suggested_command_details,
        "missing_downstream_analysis_suggestions": missing_downstream_analysis_suggestions,
        "scenario": scenario,
        "recommended_action": recommended_action,
        "external_analysis_hints": external_analysis_hints,
        "deconvolution_methods": deconvolution_methods,
        "content_preview_file_count": content_signatures.get("preview_file_count", 0),
        "content_preview_file_limit": content_signatures.get("preview_file_limit"),
        "content_verified_stages": content_verified_stage_ids,
        "function_detections": function_detections,
        "detected_functions": detected_functions,
        "reusable_result_functions": reusable_result_functions,
        "likely_iobrpy_functions": likely_iobrpy_functions,
        "content_verified_functions": content_verified_functions,
        "agent_fallback": agent_fallback,
        "checklist_display_hints": checklist_display_hints,
        "workflow_checklist": workflow_checklist,
        "unresolved_result_candidates": content_signatures.get("unresolved_result_candidates", []),
        "evidence": {
            stage_id: {
                "strong": strong_evidence.get(stage_id, []),
                "weak": weak_evidence.get(stage_id, []),
            }
            for stage_id in _ordered_stage_ids(strong_detected | weak_detected)
        },
        "roadmap": roadmap_payload,
        "stage_completion": stage_rows,
        "terminal_stage_map": _terminal_stage_map(workflow_checklist),
        "terminal_stage_map_zh": _terminal_stage_map(workflow_checklist, language="zh"),
    }
    return _enrich_workflow_checklist_payload(
        payload,
        strict_iobrpy_investigation_item_ids=_STRICT_IOBRPY_INVESTIGATION_ITEM_IDS,
    )


def _investigation_note_text(
    bucket_counts: Dict[str, int],
    sample_paths: List[str],
) -> Tuple[str, str]:
    sample_text = ", ".join(sample_paths[:3]) if sample_paths else "candidate files under the scanned path"
    sample_text_zh = "、".join(sample_paths[:3]) if sample_paths else "扫描路径下的候选文件"
    if bucket_counts.get("content_compatible_results"):
        return (
            f"CLI-native existing-result investigation confirmed additional result files such as: {sample_text}.",
            f"CLI 原生已有结果调查进一步确认了额外结果文件，例如：{sample_text_zh}。",
        )
    if bucket_counts.get("external_tool_results"):
        return (
            f"CLI-native existing-result investigation found external-tool outputs such as: {sample_text}.",
            f"CLI 原生已有结果调查发现了外部工具输出，例如：{sample_text_zh}。",
        )
    return (
        f"CLI-native existing-result investigation found likely existing result files such as: {sample_text}.",
        f"CLI 原生已有结果调查发现了疑似已有结果文件，例如：{sample_text_zh}。",
    )


def _apply_existing_result_investigation(
    payload: Dict[str, Any],
    investigation: Dict[str, Any],
) -> Dict[str, Any]:
    target_summaries = {
        item["id"]: item
        for item in investigation.get("target_summaries", [])
        if item.get("finding_count")
    }
    if not target_summaries:
        return payload

    updated_checklist: List[Dict[str, Any]] = []
    applied = False
    for item in payload.get("workflow_checklist", []):
        summary = target_summaries.get(item.get("id"))
        if not summary:
            updated_checklist.append(item)
            continue

        bucket_counts = summary.get("bucket_counts", {})
        sample_paths = summary.get("sample_paths", [])
        updated_item = dict(item)
        updated_item["investigation_applied"] = True
        updated_item["investigation_finding_count"] = summary.get("finding_count", 0)
        updated_item["investigation_bucket_counts"] = bucket_counts
        updated_item["investigation_sample_paths"] = sample_paths
        strict_iobrpy_only = updated_item.get("id") in _STRICT_IOBRPY_INVESTIGATION_ITEM_IDS

        allows_external_status = updated_item.get("id") in _EXTERNAL_STATUS_CHECKLIST_ITEM_IDS
        if bucket_counts.get("external_tool_results") and not strict_iobrpy_only:
            updated_item["checked"] = True
            updated_item["status"] = "external" if allows_external_status else "completed"
        elif bucket_counts.get("content_compatible_results") and updated_item.get("status") == "pending":
            updated_item["checked"] = True
            updated_item["status"] = "completed"
        elif (
            not strict_iobrpy_only
            and bucket_counts.get("agent_inferred_existing_results")
            and updated_item.get("status") == "pending"
        ):
            updated_item["checked"] = True
            updated_item["status"] = "partial"

        updated_checklist.append(updated_item)
        applied = True

    if not applied:
        return payload

    payload = dict(payload)
    payload["workflow_checklist"] = updated_checklist
    payload["terminal_stage_map"] = _terminal_stage_map(updated_checklist)
    payload["terminal_stage_map_zh"] = _terminal_stage_map(updated_checklist, language="zh")
    payload["existing_result_investigation_applied"] = True
    return payload


def _review_mapped_inputs(payload: Dict[str, Any]) -> None:
    """Keep the inventory visible without advertising a cross-project or wrong-scale run."""
    if payload.get("scan", {}).get("stage_parent_count", 0) > 1:
        reason = "Select a single project and verify sample membership before choosing a workflow."
        reason_zh = "请先选定一个项目并核实样本归属，再选择流程。"
    elif payload.get("current_stage") == "tpm_matrix" and any(
        item.get("linear_tpm_unverified") for item in payload.get("workflow_checklist", [])
    ):
        reason = "Only a possibly logged matrix was found. Verify the input scale and locate linear gene TPM for tme_profile."
        reason_zh = "仅找到疑似已取对数的矩阵。请核实表达尺度，使用 tme_profile 前须找到线性基因 TPM。"
    else:
        return
    payload.update(
        input_review_reason=reason, input_review_reason_zh=reason_zh,
        resume_recommended=False, rerun_recommended=False,
        suggested_commands=[], suggested_command_details=[], missing_downstream_analysis_suggestions=[],
        recommended_action={"id": "verify_inputs", "label": "Verify inputs", "why": reason, "why_zh": reason_zh},
        scenario={"id": "verify_inputs", "label": "Verify inputs", "summary": reason, "summary_zh": reason_zh,
                  "recommended_choice": "verify_inputs", "choice_details": []},
        decision_prompt=reason, choices=["verify_inputs"],
    )


def map_pipeline_path(
    path: Path,
    *,
    max_depth: int = 8,
    max_entries: int = 8000,
    quick: bool = False,
    focus: Optional[Iterable[str]] = None,
    investigate_existing: bool = False,
    auto_scan_retry: bool = True,
    auto_investigate_existing: bool = True,
) -> Dict[str, Any]:
    requested_focus = list(focus or [])
    focus = requested_focus
    requested_limits = {
        "max_depth": max_depth,
        "max_entries": max_entries,
        "quick": quick,
        "focus": requested_focus,
    }
    planning_payload: Optional[Dict[str, Any]] = None
    planning_focus_roots: List[str] = []
    deep_scan_plan_performed = False
    if not quick and not requested_focus and path.exists() and path.is_dir():
        planning_adaptive_limits = _suggest_initial_scan_limits(
            path,
            max_depth=max_depth,
            max_entries=max_entries,
            quick=True,
            focus=None,
        )
        planning_effective_limits = planning_adaptive_limits["effective"]
        planning_payload = analyze_pipeline_path(
            path,
            max_depth=int(planning_effective_limits["max_depth"]),
            max_entries=int(planning_effective_limits["max_entries"]),
            quick=True,
            focus=None,
        )
        planning_focus_roots = _recommended_deep_focus_roots(planning_payload)
        if planning_focus_roots:
            focus = planning_focus_roots
        deep_scan_plan_performed = True
    use_unbounded_entries_for_focused_deep_scan = (
        not quick
        and bool(focus)
        and int(requested_limits.get("max_entries", 0)) == _DEFAULT_MAP_MAX_ENTRIES
    )
    adaptive_limits = _suggest_initial_scan_limits(
        path,
        max_depth=max_depth,
        max_entries=max_entries,
        quick=quick,
        focus=focus,
    )
    effective_limits = adaptive_limits["effective"]
    max_depth = int(effective_limits["max_depth"])
    max_entries = int(effective_limits["max_entries"])
    if use_unbounded_entries_for_focused_deep_scan:
        max_entries = 0
    initial_limits = {
        "max_depth": max_depth,
        "max_entries": max_entries,
        "quick": quick,
        "focus": list(focus or []),
    }
    auto_scan_retry_performed = False
    auto_scan_retry_reason = ""
    auto_investigate_reason_ids: List[str] = []
    payload = analyze_pipeline_path(
        path, max_depth=max_depth, max_entries=max_entries, quick=quick, focus=focus,
        discover_unfocused=deep_scan_plan_performed,
    )

    if auto_scan_retry and payload.get("success") and payload.get("scan_retry_recommended"):
        retry_limits = payload.get("scan_retry_limits", {})
        retry_max_depth = int(retry_limits.get("max_depth", max_depth))
        retry_max_entries = int(retry_limits.get("max_entries", max_entries))
        if retry_max_depth != max_depth or retry_max_entries != max_entries:
            auto_scan_retry_reason = payload.get("scan_warning", "")
            payload = analyze_pipeline_path(
                path, max_depth=retry_max_depth, max_entries=retry_max_entries, quick=False, focus=focus,
                discover_unfocused=deep_scan_plan_performed,
            )
            auto_scan_retry_performed = True

    if payload.get("success"):
        if auto_investigate_existing and payload.get("agent_fallback", {}).get("recommended"):
            auto_investigate_reason_ids = _auto_investigation_reason_ids(payload)
        should_investigate = investigate_existing or bool(auto_investigate_reason_ids)
        payload["requested_scan_limits"] = requested_limits
        payload["initial_scan_limits"] = initial_limits
        payload["effective_initial_scan_limits"] = initial_limits
        payload["adaptive_scan_limits"] = adaptive_limits
        payload["adaptive_scan_limits_applied"] = bool(adaptive_limits.get("applied"))
        payload["adaptive_scan_limit_reasons"] = list(adaptive_limits.get("reason_ids", []))
        payload["auto_scan_retry_performed"] = auto_scan_retry_performed
        payload["auto_investigate_existing_performed"] = should_investigate and not investigate_existing
        payload["auto_investigate_existing_reason_ids"] = auto_investigate_reason_ids
        payload["automatic_scan_behaviors"] = {
            "auto_scan_retry_enabled": auto_scan_retry,
            "auto_investigate_existing_enabled": auto_investigate_existing,
            "quick_requested": quick,
            "adaptive_scan_limits_enabled": True,
            "focused_deep_scan_uses_unbounded_entries": use_unbounded_entries_for_focused_deep_scan,
        }
        payload["deep_scan_plan_performed"] = deep_scan_plan_performed
        payload["deep_scan_plan_focus_roots"] = planning_focus_roots
        if planning_payload is not None:
            payload["deep_scan_plan"] = {
                "strategy": "quick_plan_then_focus",
                "planning_scan_limits": planning_payload.get("initial_scan_limits", planning_payload.get("scan", {})),
                "planning_detected_focus_roots": planning_focus_roots,
            }
        if auto_scan_retry_reason:
            payload["auto_scan_retry_reason"] = auto_scan_retry_reason
        if auto_scan_retry_performed and payload.get("scan_retry_recommended"):
            payload["scan_retry_recommended"] = False
            payload["manual_scan_retry_not_recommended"] = True
            payload["retry_exhausted"] = True
            payload["suppressed_scan_retry_command"] = payload.get("scan_retry_command")
            payload["suppressed_scan_retry_limits"] = payload.get("scan_retry_limits", {})
            payload["scan_retry_command"] = None
            payload["scan_retry_limits"] = {}
        if should_investigate:
            payload["existing_result_investigation"] = investigate_existing_results(
                path,
                payload,
                auto_scan_retry_performed=auto_scan_retry_performed,
                auto_triggered=bool(auto_investigate_reason_ids) and not investigate_existing,
                initial_limits=initial_limits,
                focus=focus,
            )
            payload = _enrich_function_detections_with_investigation(payload, payload["existing_result_investigation"])
            payload = _apply_existing_result_investigation(payload, payload["existing_result_investigation"])
            payload = _enrich_workflow_checklist_payload(
                payload,
                strict_iobrpy_investigation_item_ids=_STRICT_IOBRPY_INVESTIGATION_ITEM_IDS,
            )
        _review_mapped_inputs(payload)
        payload["agent_rendering_hints"] = _agent_rendering_hints_payload(payload)

    return payload


# Load extracted helpers after the runtime hooks used by integrations.
from .pipeline_map_definitions import (
    _RESUME_CHOICES,
    _STAGE_TO_NODE,
    _NON_IMPLIED_STAGE_IDS,
    _WEAK_STAGE_REQUIRES_CONTENT,
    _NEXT_COMMANDS,
    _SCENARIO_LABELS,
    _CHOICE_LABELS,
    _QUICK_MAX_PREVIEW_FILES,
    _FOCUSED_DEEP_MAX_PREVIEW_FILES,
    _FULL_MAX_PREVIEW_FILES,
    _EXTERNAL_ANALYSIS_HINTS,
    _DECONVOLUTION_METHOD_SPECS,
    _WRAPPER_DEFAULT_DECONVOLUTION_IDS,
    _WRAPPER_DEFAULT_DECONVOLUTION_ID_SET,
    _IPS_SUFFIX_COLUMNS,
    _DECONVOLUTION_FUNCTION_ID_BY_CANONICAL,
    _FUNCTION_STATUS_ORDER,
    _STRICT_IOBRPY_STAGE_IDS,
    _STRICT_IOBRPY_INVESTIGATION_STAGE_IDS,
    _STRICT_IOBRPY_INVESTIGATION_ITEM_IDS,
    _EXTERNAL_STATUS_CHECKLIST_ITEM_IDS,
    _FUNCTION_DETECTION_SPECS,
    _STAGE_USER_COPY,
    _WORKFLOW_CHECKLIST_GROUPS,
    _AGENT_FALLBACK_RESULT_BUCKETS,
    _AGENT_FALLBACK_TERM_OVERRIDES,
    _GENERIC_INVESTIGATION_TERMS,
)

from .pipeline_map_content import (
    _is_text_like_result,
    _read_text_preview,
    _matches_marker_groups,
    _first_nonempty_lines,
    _split_table_line,
    _preview_table_rows,
    _preview_header,
    _preview_feature_columns,
    _lowered_columns,
    _preview_deconvolution_feature_columns,
    _looks_like_delimited_result_name,
    _canonical_deconvolution_method_id,
    _infer_deconvolution_method_ids_from_columns,
    _collect_merged_deconvolution_method_matches,
    _looks_like_star_count_matrix_path,
    _looks_like_hla_per_sample_result_path,
    _should_force_preview_result,
    _looks_like_confident_tpm_path_match,
    _load_pickled_resource,
    _looks_like_gene_list,
    _collect_signature_name_variants,
    _known_signature_score_columns,
    _coerce_string_list,
    _lr_output_columns_for_network,
    _known_ligand_receptor_columns,
    _ENSEMBL_GENE_ID_PATTERN,
    _ENTREZ_GENE_ID_PATTERN,
    _GENE_SYMBOL_PATTERN,
    _SAMPLE_LIKE_IDENTIFIER_PATTERN,
    _looks_like_sample_identifier,
    _looks_like_gene_identifier,
    _looks_like_fastp_report,
    _suppa_psi_kind,
    _looks_like_suppa_event_psi,
    _looks_like_salmon_quant,
    _looks_like_star_reads_per_gene,
    _looks_like_featurecounts_matrix,
    _looks_like_expression_matrix,
    _looks_like_tpm_like_expression_matrix,
    _looks_like_count_matrix,
    _looks_like_signature_scoring,
    _has_numeric_table_data,
    _looks_like_cibersort_output,
    _looks_like_ips_output,
    _looks_like_estimate_output,
    _looks_like_mcpcounter_output,
    _looks_like_quantiseq_output,
    _looks_like_epic_output,
    _looks_like_bayesprism_output,
    _looks_like_clustering_output,
    _looks_like_ligand_receptor_output,
    _HLA_ALLELE_PATTERN,
    _HLA_SAMPLE_HEADER_TOKENS,
    _HLA_CLASS_I_HEADER_GROUPS,
    _HLA_LOCUS_HEADER_TOKENS,
    _TCR_BCR_HEADER_TOKEN_GROUPS,
    _TCR_BCR_CHAIN_TOKENS,
    _EXTERNAL_HINT_CONFIDENCE_RANK,
    _has_tcr_bcr_repertoire_context,
    _has_explicit_hla_result_context,
    _has_non_hla_downstream_context,
    _preview_header_tokens,
    _contains_token_group,
    _external_hla_hint_profile,
    _external_tcr_bcr_hint_profile,
    _external_hint_profile,
    _looks_like_hla_merged,
    _looks_like_spechla_result,
    _looks_like_trust4_output,
    _FUNCTION_CONTENT_CHECKERS,
)

from .pipeline_map_detection import (
    _has_iobrpy_context,
    _dedupe_matches,
    _function_status_label,
    _function_status_label_zh,
    _merge_function_status,
    _default_function_note,
    _function_stage_matches,
    _function_detection_payload,
    _collect_function_name_matches,
    _collect_function_content_matches,
    _detect_generic_stage_content_matches,
    _external_hint_content_matches,
    _looks_like_external_tcr_bcr_result_path,
    _external_hint_match_rank,
    _filter_external_hint_matches,
    _has_native_hla_result_evidence,
    _resolve_function_status,
    _aggregate_wrapper_detections,
    _detect_content_signatures,
)

from .pipeline_map_guidance import (
    _localized_group_value,
    _agent_term_tokens,
    _dedupe_terms,
    _checklist_marker,
    _workflow_checklist,
    _resolve_supported_weak_stages,
    _stage_confidence,
    _stage_completion_rows,
    _infer_next_stage_ids,
    _infer_suggested_commands,
    _RESOURCE_SENSITIVE_PARAMETER_NAMES,
    _command_id_from_invocation,
    _agent_command_hint,
    _agent_command_template,
    _fallback_parameter_placeholder,
    _parameter_hints_for_command,
    _suggested_command_detail,
    _suggested_command_details,
    _missing_downstream_suggestion,
    _missing_downstream_analysis_suggestions,
    _extend_suggested_commands,
    _enrich_scenario_with_command_details,
    _infer_decision_prompt,
    _infer_resume_recommendation,
    _roadmap_links,
    _agent_fallback_targets,
    _agent_fallback_payload,
)

from .pipeline_map_investigation import (
    _auto_investigation_reason_ids,
    _function_result_source_labels,
    _empty_function_detection,
    _function_investigation_records,
    _function_result_source_id,
    _build_function_detection_from_sources,
    _wrapper_entry_hints_from_detections,
    _function_has_confirmed_native_evidence,
    _deconvolution_methods_from_function_detections,
    _refresh_payload_from_function_detections,
    _enrich_function_detections_with_investigation,
    _candidate_has_iobrpy_context,
    _preview_excerpt,
    _investigation_target_path_matches,
    _investigation_content_target_ids,
    _candidate_external_hint_ids,
    _build_existing_result_finding,
    _target_summary_rows,
    investigate_existing_results,
    _ordered_labels,
    _aggregate_external_hint_profiles,
    _detect_external_analysis_hints,
)

