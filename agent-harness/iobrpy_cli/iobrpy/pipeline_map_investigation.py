"""Investigation and reconciliation of existing results.

Runtime hooks stay on the original module to preserve its public integration API.
"""

from __future__ import annotations

import os
from collections import deque
from pathlib import Path
from typing import Any, Callable, Dict, Iterable, List, Optional, Set, Tuple

from . import pipeline_map as _host
from .pipeline_map_scan import _pattern_matcher, _resolve_focus_roots, _scan_entry_kind


def _auto_investigation_reason_ids(payload: Dict[str, Any]) -> List[str]:
    fallback_reason_ids = list(payload.get("agent_fallback", {}).get("reason_ids", []))
    current_confidence = str(payload.get("current_stage_confidence", "none"))
    external_hints_present = bool(payload.get("external_analysis_hints"))
    auto_reason_ids: List[str] = []
    for reason_id in fallback_reason_ids:
        if reason_id in {"scan_limited", "likely_iobrpy_results_need_review", "reusable_results_need_review"}:
            auto_reason_ids.append(reason_id)
        elif (
            reason_id == "ambiguous_checklist_sections"
            and current_confidence in {"low", "none"}
            and not external_hints_present
        ):
            auto_reason_ids.append(reason_id)
    return _host._dedupe_terms(auto_reason_ids)

def _function_result_source_labels(source_id: str) -> Tuple[str, str]:
    labels = {
        "content_compatible_results": ("Content-compatible", "内容匹配"),
        "agent_inferred_existing_results": ("Existing results inferred", "已推断存在结果"),
        "external_tool_results": ("External-tool results", "外部工具结果"),
        "pending": ("Not yet confirmed", "尚未确认"),
    }
    return labels.get(source_id, (source_id.replace("_", " ").title(), source_id))

def _empty_function_detection(spec: Dict[str, Any]) -> Dict[str, Any]:
    return _host._function_detection_payload(
        spec,
        status="not_detected",
        evidence=[],
        matched_by_name=[],
        matched_by_content=[],
    )

def _function_investigation_records(
    investigation: Dict[str, Any],
) -> Dict[str, Dict[str, Any]]:
    records: Dict[str, Dict[str, Any]] = {}
    known_ids = {spec["id"] for spec in _host._FUNCTION_DETECTION_SPECS}
    for finding in investigation.get("findings", []):
        relpath = finding.get("relpath", "")
        bucket_id = finding.get("bucket_id", "agent_inferred_existing_results")
        matched_ids = {
            function_id
            for function_id in finding.get("matched_function_ids", [])
            if function_id in known_ids
        }
        confirmed_ids = {
            function_id
            for function_id in finding.get("confirmed_related_function_ids", [])
            if function_id in known_ids
        }
        for function_id in matched_ids | confirmed_ids:
            record = records.setdefault(
                function_id,
                {
                    "finding_count": 0,
                    "bucket_counts": {},
                    "bucket_paths": {
                        "content_compatible_results": [],
                        "agent_inferred_existing_results": [],
                        "external_tool_results": [],
                    },
                    "confirmed_paths": [],
                },
            )
            record["finding_count"] += 1
            record["bucket_counts"][bucket_id] = record["bucket_counts"].get(bucket_id, 0) + 1
            if relpath and relpath not in record["bucket_paths"].setdefault(bucket_id, []):
                record["bucket_paths"][bucket_id].append(relpath)
            if function_id in confirmed_ids and relpath and relpath not in record["confirmed_paths"]:
                record["confirmed_paths"].append(relpath)

    for record in records.values():
        for bucket_id, paths in list(record.get("bucket_paths", {}).items()):
            record["bucket_paths"][bucket_id] = _host._dedupe_matches(paths, limit=max(len(paths), 1))
        confirmed_paths = record.get("confirmed_paths", [])
        record["confirmed_paths"] = _host._dedupe_matches(confirmed_paths, limit=max(len(confirmed_paths), 1))
    return records

def _function_result_source_id(
    status: str,
    investigation_record: Optional[Dict[str, Any]] = None,
) -> str:
    bucket_counts = (investigation_record or {}).get("bucket_counts", {})
    if status == "confirmed_by_content" or bucket_counts.get("content_compatible_results"):
        return "content_compatible_results"
    if status in {"likely_iobrpy_result", "reusable_result"} or bucket_counts.get("agent_inferred_existing_results"):
        return "agent_inferred_existing_results"
    if bucket_counts.get("external_tool_results"):
        return "external_tool_results"
    return "pending"

def _build_function_detection_from_sources(
    spec: Dict[str, Any],
    *sources: Dict[str, Any],
    investigation_record: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    source_items = [item for item in sources if item]
    bucket_paths = (investigation_record or {}).get("bucket_paths", {})
    inferred_paths = list(bucket_paths.get("agent_inferred_existing_results", []))
    confirmed_paths = list((investigation_record or {}).get("confirmed_paths", []))
    external_paths = list(bucket_paths.get("external_tool_results", []))
    bucket_counts = dict((investigation_record or {}).get("bucket_counts", {}))
    finding_count = int((investigation_record or {}).get("finding_count", 0))
    strict_iobrpy_only = bool(set(spec.get("stage_ids", [])).intersection(_host._STRICT_IOBRPY_INVESTIGATION_STAGE_IDS))

    if strict_iobrpy_only:
        inferred_paths = []
        external_paths = []
        if not confirmed_paths:
            bucket_counts.pop("agent_inferred_existing_results", None)
            bucket_counts.pop("external_tool_results", None)

    inferred_status = "not_detected"
    if confirmed_paths:
        inferred_status = "confirmed_by_content"
    elif inferred_paths:
        inferred_status = "reusable_result" if spec.get("policy") == "reusable" else "likely_iobrpy_result"

    status = _host._merge_function_status(
        *(item.get("status", "not_detected") for item in source_items),
        inferred_status,
    )
    matched_by_name = _host._dedupe_matches(
        match
        for item in source_items
        for match in item.get("matched_by_name", [])
    )
    matched_by_content = _host._dedupe_matches(
        match
        for item in source_items
        for match in item.get("matched_by_content", [])
    )
    for relpath in inferred_paths:
        if relpath not in matched_by_name:
            matched_by_name.append(relpath)
    for relpath in confirmed_paths:
        if relpath not in matched_by_content:
            matched_by_content.append(relpath)

    evidence = _host._dedupe_matches(
        match
        for item in source_items
        for match in item.get("evidence", [])
    )
    for relpath in confirmed_paths + inferred_paths:
        if relpath not in evidence:
            evidence.append(relpath)
    evidence = _host._dedupe_matches(evidence, limit=max(len(evidence), 1))
    matched_by_name = _host._dedupe_matches(matched_by_name, limit=max(len(matched_by_name), 1))
    matched_by_content = _host._dedupe_matches(matched_by_content, limit=max(len(matched_by_content), 1))

    payload = _host._function_detection_payload(
        spec,
        status=status,
        evidence=evidence,
        matched_by_name=matched_by_name,
        matched_by_content=matched_by_content,
    )
    source_id = _function_result_source_id(status, investigation_record)
    source_label, source_label_zh = _function_result_source_labels(source_id)
    investigation_evidence = confirmed_paths + inferred_paths + external_paths
    payload.update(
        {
            "result_source_id": source_id,
            "result_source_label": source_label,
            "result_source_label_zh": source_label_zh,
            "investigation_applied": bool(investigation_record),
            "investigation_finding_count": finding_count,
            "investigation_bucket_counts": bucket_counts,
            "investigation_evidence": _host._dedupe_matches(investigation_evidence, limit=max(len(investigation_evidence), 1)),
            "investigation_confirmed_evidence": _host._dedupe_matches(confirmed_paths, limit=max(len(confirmed_paths), 1)),
            "investigation_inferred_evidence": _host._dedupe_matches(inferred_paths, limit=max(len(inferred_paths), 1)),
            "investigation_external_evidence": _host._dedupe_matches(external_paths, limit=max(len(external_paths), 1)),
        }
    )
    return payload

def _wrapper_entry_hints_from_detections(function_detections: List[Dict[str, Any]]) -> List[str]:
    entries: Set[str] = set()
    for detection in function_detections:
        for relpath in (
            detection.get("evidence", [])
            + detection.get("matched_by_name", [])
            + detection.get("matched_by_content", [])
            + detection.get("investigation_evidence", [])
        ):
            if not relpath:
                continue
            normalized = _host._normalize_relpath(Path(relpath))
            if normalized == ".":
                continue
            entries.add(normalized)
            parts = Path(normalized).parts
            for depth in range(1, len(parts)):
                entries.add(_host._normalize_relpath(Path(*parts[:depth])))
    return sorted(entries)

def _function_has_confirmed_native_evidence(detection: Dict[str, Any]) -> bool:
    return bool(
        detection.get("matched_by_content")
        or detection.get("investigation_confirmed_evidence")
    )

def _deconvolution_methods_from_function_detections(function_detections: List[Dict[str, Any]]) -> Dict[str, Any]:
    raw_detection_by_id = {item["id"]: item for item in function_detections}
    detection_by_id = {
        _host._canonical_deconvolution_method_id(item["id"]): item
        for item in function_detections
    }
    default_specs = [
        spec for spec in _host._DECONVOLUTION_METHOD_SPECS if spec["id"] in _host._WRAPPER_DEFAULT_DECONVOLUTION_ID_SET
    ]
    optional_specs = [
        spec for spec in _host._DECONVOLUTION_METHOD_SPECS if spec["id"] not in _host._WRAPPER_DEFAULT_DECONVOLUTION_ID_SET
    ]
    detected_ids: List[str] = []
    detected_labels: List[str] = []
    optional_detected_ids: List[str] = []
    optional_detected_labels: List[str] = []
    evidence: Dict[str, List[str]] = {}
    for spec in _host._DECONVOLUTION_METHOD_SPECS:
        detection = detection_by_id.get(spec["id"], {})
        if detection.get("status") in {None, "", "not_detected"}:
            continue
        if not _function_has_confirmed_native_evidence(detection):
            continue
        if spec["id"] in _host._WRAPPER_DEFAULT_DECONVOLUTION_ID_SET:
            detected_ids.append(spec["id"])
            detected_labels.append(spec["label"])
        else:
            optional_detected_ids.append(spec["id"])
            optional_detected_labels.append(spec["label"])
        evidence[spec["id"]] = _host._dedupe_matches(
            detection.get("matched_by_content", []) + detection.get("investigation_confirmed_evidence", []),
            limit=max(
                len(detection.get("matched_by_content", [])) + len(detection.get("investigation_confirmed_evidence", [])),
                1,
            ),
        )

    default_detected_ids = [spec["id"] for spec in default_specs if spec["id"] in detected_ids]
    default_detected_labels = [spec["label"] for spec in default_specs if spec["id"] in detected_ids]
    default_missing_ids = [spec["id"] for spec in default_specs if spec["id"] not in detected_ids]
    default_missing_labels = [spec["label"] for spec in default_specs if spec["id"] not in detected_ids]
    all_detected_ids = [spec["id"] for spec in _host._DECONVOLUTION_METHOD_SPECS if spec["id"] in set(detected_ids + optional_detected_ids)]
    all_detected_labels = [spec["label"] for spec in _host._DECONVOLUTION_METHOD_SPECS if spec["id"] in set(all_detected_ids)]
    all_missing_ids = [spec["id"] for spec in _host._DECONVOLUTION_METHOD_SPECS if spec["id"] not in set(all_detected_ids)]
    all_missing_labels = [spec["label"] for spec in _host._DECONVOLUTION_METHOD_SPECS if spec["id"] not in set(all_detected_ids)]

    wrapper_evidence = _host._dedupe_matches(
        raw_detection_by_id.get("tme_profile", {}).get("evidence", [])
        + raw_detection_by_id.get("runall", {}).get("evidence", []),
        limit=12,
    )
    wrapper_statuses = {
        raw_detection_by_id.get("tme_profile", {}).get("status"),
        raw_detection_by_id.get("runall", {}).get("status"),
    }
    wrapper_bundle_confirmed = bool(wrapper_evidence and "confirmed_by_content" in wrapper_statuses)
    return {
        "total_supported": len(_host._DECONVOLUTION_METHOD_SPECS),
        "total_available": len(_host._DECONVOLUTION_METHOD_SPECS),
        "default_bundle_total": len(default_specs),
        "detected_ids": all_detected_ids,
        "detected_labels": all_detected_labels,
        "detected_count": len(all_detected_ids),
        "missing_ids": all_missing_ids,
        "missing_labels": all_missing_labels,
        "default_bundle_ids": list(_host._WRAPPER_DEFAULT_DECONVOLUTION_IDS),
        "default_bundle_detected_ids": default_detected_ids,
        "default_bundle_detected_labels": default_detected_labels,
        "default_bundle_detected_count": len(default_detected_ids),
        "default_bundle_missing_ids": default_missing_ids,
        "default_bundle_missing_labels": default_missing_labels,
        "optional_ids": [spec["id"] for spec in optional_specs],
        "optional_labels": [spec["label"] for spec in optional_specs],
        "optional_detected_ids": optional_detected_ids,
        "optional_detected_labels": optional_detected_labels,
        "optional_missing_ids": [spec["id"] for spec in optional_specs if spec["id"] not in optional_detected_ids],
        "optional_missing_labels": [
            spec["label"] for spec in optional_specs if spec["id"] not in optional_detected_ids
        ],
        "evidence": evidence,
        "wrapper_bundle_confirmed": wrapper_bundle_confirmed,
        "wrapper_bundle_evidence": wrapper_evidence,
        "inferred_from_wrapper_ids": [],
    }

def _refresh_payload_from_function_detections(payload: Dict[str, Any]) -> Dict[str, Any]:
    if not payload.get("success"):
        return payload

    rules = _host.load_pipeline_map_rules()
    stage_index = {stage["id"]: stage for stage in rules.get("stages", [])}
    function_detections = list(payload.get("function_detections", []))
    strong_detected = set(payload.get("strong_detected_stages", []))
    supported_weak = set(payload.get("supported_weak_stages", []))
    weak_detected = set(payload.get("weak_hint_stages", [])) | supported_weak
    strong_evidence = {
        stage_id: list(values.get("strong", []))
        for stage_id, values in payload.get("evidence", {}).items()
    }
    weak_evidence = {
        stage_id: list(values.get("weak", []))
        for stage_id, values in payload.get("evidence", {}).items()
    }
    content_verified_stage_ids = set(payload.get("content_verified_stages", []))

    for detection in function_detections:
        if detection.get("status") == "confirmed_by_content":
            for stage_id in detection.get("stage_ids", []):
                strong_detected.add(stage_id)
                content_verified_stage_ids.add(stage_id)
                strong_evidence.setdefault(stage_id, [])
                for evidence in detection.get("matched_by_content", []):
                    if evidence not in strong_evidence[stage_id]:
                        strong_evidence[stage_id].append(evidence)
        elif detection.get("status") in {"likely_iobrpy_result", "reusable_result"}:
            for stage_id in detection.get("stage_ids", []):
                weak_detected.add(stage_id)
                weak_evidence.setdefault(stage_id, [])
                for evidence in detection.get("evidence", []):
                    if evidence not in weak_evidence[stage_id]:
                        weak_evidence[stage_id].append(evidence)

    supported_weak = _host._resolve_supported_weak_stages(strong_detected, weak_detected, stage_index)
    completed = strong_detected | supported_weak
    ordered_completed = _host._ordered_stage_ids(completed)
    current_stage = _host._find_current_stage(completed, stage_index)
    current_label = _host._localized_copy_value(_host._stage_copy(current_stage, stage_index), "label") if current_stage else "Unclassified"
    current_label_zh = _host._localized_copy_value(_host._stage_copy(current_stage, stage_index), "label", "zh") if current_stage else "未分类"
    next_stage_ids = _host._infer_next_stage_ids(completed)
    deconvolution_methods = _deconvolution_methods_from_function_detections(function_detections)
    missing_downstream_analysis_suggestions = _host._missing_downstream_analysis_suggestions(completed, deconvolution_methods)
    suggested_commands = _host._extend_suggested_commands(
        _host._infer_suggested_commands(completed, next_stage_ids),
        missing_downstream_analysis_suggestions,
    )
    suggested_command_details = _host._suggested_command_details(suggested_commands)
    current_confidence = _host._stage_confidence(current_stage, strong_detected, supported_weak, completed) if current_stage else "none"
    supplementary_stages = _host._supplementary_stage_ids(completed, stage_index, current_stage)
    choices = _host._RESUME_CHOICES if _host._infer_resume_recommendation(completed) else ["start_pipeline", "inspect_commands"]
    scenario_id = _host._classify_scenario(completed, strong_detected | supported_weak, current_stage)
    scenario = _host._scenario_payload(
        scenario_id,
        completed_labels=_ordered_labels(completed, stage_index),
        next_labels=_ordered_labels(next_stage_ids, stage_index),
        choices=choices,
        current_stage=current_stage,
        suggested_commands=suggested_commands,
        scenario_labels=_host._SCENARIO_LABELS,
        choice_labels=_host._CHOICE_LABELS,
        next_commands=_host._NEXT_COMMANDS,
    )
    scenario = _host._enrich_scenario_with_command_details(scenario)
    recommended_action = _host._recommended_action(
        scenario,
        scenario.get("choice_details", []),
        choice_labels=_host._CHOICE_LABELS,
    )
    workflow_checklist = _host._workflow_checklist(
        completed,
        strong_evidence,
        payload.get("external_analysis_hints", []),
        deconvolution_methods,
        stage_index,
    )
    detected_functions = _host._dedupe_matches(
        [item["id"] for item in function_detections if item.get("status") != "not_detected"],
        limit=len(_host._FUNCTION_DETECTION_SPECS),
    )
    reusable_result_functions = _host._dedupe_matches(
        [item["id"] for item in function_detections if item.get("status") == "reusable_result"],
        limit=len(_host._FUNCTION_DETECTION_SPECS),
    )
    likely_iobrpy_functions = _host._dedupe_matches(
        [item["id"] for item in function_detections if item.get("status") == "likely_iobrpy_result"],
        limit=len(_host._FUNCTION_DETECTION_SPECS),
    )
    content_verified_functions = _host._dedupe_matches(
        [item["id"] for item in function_detections if item.get("status") == "confirmed_by_content"],
        limit=len(_host._FUNCTION_DETECTION_SPECS),
    )
    roadmap = _host._roadmap_links(rules)
    roadmap_progress = _host._roadmap_progress_text(
        completed,
        current_stage,
        next_stage_ids,
        ordered_stage_ids=_host._ordered_stage_ids,
        stage_to_node=_host._STAGE_TO_NODE,
    )
    roadmap_payload = {
        **roadmap,
        "current_node": _host._STAGE_TO_NODE.get(current_stage, "Unclassified"),
        "next_nodes": _host._next_nodes(next_stage_ids, _host._STAGE_TO_NODE),
        "completed_nodes_text": roadmap_progress["completed_text"],
        "next_nodes_text": roadmap_progress["next_text"],
        "position_summary": roadmap_progress["sentence"],
    }
    stage_rows = _host._stage_completion_rows(
        rules,
        stage_index,
        strong_detected,
        supported_weak,
        completed,
        strong_evidence,
        weak_evidence,
    )
    evidence = {
        stage_id: {
            "strong": _host._dedupe_matches(strong_evidence.get(stage_id, []), limit=max(len(strong_evidence.get(stage_id, [])), 1)),
            "weak": _host._dedupe_matches(weak_evidence.get(stage_id, []), limit=max(len(weak_evidence.get(stage_id, [])), 1)),
        }
        for stage_id in _host._ordered_stage_ids(strong_detected | weak_detected)
    }
    scan_meta = {
        "scan_retry_recommended": payload.get("scan_retry_recommended"),
        "scan_warning": payload.get("scan_warning"),
        "scan_retry_command": payload.get("scan_retry_command"),
        "scan_retry_limits": payload.get("scan_retry_limits", {}),
    }
    agent_fallback = _host._agent_fallback_payload(
        workflow_checklist,
        function_detections,
        payload.get("external_analysis_hints", []),
        scan_meta,
        likely_iobrpy_functions,
        reusable_result_functions,
    )

    payload = dict(payload)
    payload.update(
        {
            "strong_detected_stages": _host._ordered_stage_ids(strong_detected),
            "supported_weak_stages": _host._ordered_stage_ids(supported_weak),
            "weak_hint_stages": _host._ordered_stage_ids(weak_detected - supported_weak - strong_detected),
            "detected_stages": _host._ordered_stage_ids(strong_detected | supported_weak),
            "completed_stages": ordered_completed,
            "inferred_stages": _host._ordered_stage_ids(_host._closure_with_implies(completed, stage_index) - completed),
            "completed_stage_labels": _ordered_labels(ordered_completed, stage_index),
            "completed_stage_labels_zh": _ordered_labels(ordered_completed, stage_index, language="zh"),
            "completed_stage_summaries": _host._stage_summary_list(ordered_completed, stage_index, completed=True),
            "current_stage": current_stage,
            "current_label": current_label,
            "current_label_zh": current_label_zh,
            "current_stage_confidence": current_confidence,
            "supplementary_stages": supplementary_stages,
            "supplementary_stage_labels": _ordered_labels(supplementary_stages, stage_index),
            "supplementary_stage_labels_zh": _ordered_labels(supplementary_stages, stage_index, language="zh"),
            "supplementary_stage_summaries": _host._stage_summary_list(supplementary_stages, stage_index, completed=True),
            "next_stages": next_stage_ids,
            "next_stage_labels": _ordered_labels(next_stage_ids, stage_index),
            "next_stage_labels_zh": _ordered_labels(next_stage_ids, stage_index, language="zh"),
            "next_step_summaries": _host._stage_summary_list(next_stage_ids, stage_index, completed=False),
            "resume_candidates": next_stage_ids,
            "rerun_candidates": [current_stage, "runall"] if current_stage else ["runall"],
            "resume_recommended": _host._infer_resume_recommendation(completed),
            "rerun_recommended": not _host._infer_resume_recommendation(completed),
            "decision_prompt": _host._infer_decision_prompt(completed, next_stage_ids, current_label),
            "choices": choices,
            "suggested_commands": suggested_commands,
            "suggested_command_details": suggested_command_details,
            "missing_downstream_analysis_suggestions": missing_downstream_analysis_suggestions,
            "scenario": scenario,
            "recommended_action": recommended_action,
            "deconvolution_methods": deconvolution_methods,
            "content_verified_stages": _host._ordered_stage_ids(content_verified_stage_ids),
            "detected_functions": detected_functions,
            "reusable_result_functions": reusable_result_functions,
            "likely_iobrpy_functions": likely_iobrpy_functions,
            "content_verified_functions": content_verified_functions,
            "agent_fallback": agent_fallback,
            "agent_rendering_hints": _host._agent_rendering_hints_payload(payload),
            "workflow_checklist": workflow_checklist,
            "evidence": evidence,
            "roadmap": roadmap_payload,
            "stage_completion": stage_rows,
            "terminal_stage_map": _host._terminal_stage_map(workflow_checklist),
            "terminal_stage_map_zh": _host._terminal_stage_map(workflow_checklist, language="zh"),
        }
    )
    return payload

def _enrich_function_detections_with_investigation(
    payload: Dict[str, Any],
    investigation: Dict[str, Any],
) -> Dict[str, Any]:
    if not payload.get("success"):
        return payload

    existing_by_id = {
        item["id"]: dict(item)
        for item in payload.get("function_detections", [])
    }
    investigation_records = _function_investigation_records(investigation)
    updated_by_id: Dict[str, Dict[str, Any]] = {}

    for spec in _host._FUNCTION_DETECTION_SPECS:
        existing = existing_by_id.get(spec["id"], _empty_function_detection(spec))
        updated_by_id[spec["id"]] = _build_function_detection_from_sources(
            spec,
            existing,
            investigation_record=investigation_records.get(spec["id"]),
        )

    wrapper_entries = _wrapper_entry_hints_from_detections(list(updated_by_id.values()))
    wrapper_detections = _host._aggregate_wrapper_detections(wrapper_entries, updated_by_id)
    spec_index = {spec["id"]: spec for spec in _host._FUNCTION_DETECTION_SPECS}
    for wrapper_detection in wrapper_detections:
        spec = spec_index[wrapper_detection["id"]]
        existing = updated_by_id.get(spec["id"], _empty_function_detection(spec))
        updated_by_id[spec["id"]] = _build_function_detection_from_sources(
            spec,
            existing,
            wrapper_detection,
            investigation_record=investigation_records.get(spec["id"]),
        )

    payload = dict(payload)
    payload["function_detections"] = [
        updated_by_id[spec["id"]]
        for spec in _host._FUNCTION_DETECTION_SPECS
        if spec["id"] in updated_by_id
    ]
    return _refresh_payload_from_function_detections(payload)

def _candidate_has_iobrpy_context(relpath: str, spec: Dict[str, Any]) -> bool:
    for key in ("content_context", "name_context"):
        family = spec.get(key)
        if family and _host._has_iobrpy_context(relpath, family):
            return True

    lower = relpath.lower()
    stage_ids = set(spec.get("stage_ids", []))
    if stage_ids.intersection({"signature_scoring", "deconvolution", "ligand_receptor", "clustering"}):
        if (
            any(
                token in lower
                for token in (
                    "04-signatures",
                    "05-tme",
                    "06-lr_cal",
                    "01-signatures",
                    "02-tme",
                    "03-lr_cal",
                    "deconvo_merged",
                )
            )
            or _host._path_has_part_tokens(relpath, "tme", "profile")
        ):
            return True
    if stage_ids.intersection({"salmon_quant", "salmon_merge", "prepare_salmon", "tpm_matrix"}):
        if any(token in lower for token in ("02-salmon", "03-tpm", "prepare_salmon", "merge_salmon")) or _host._path_has_part_token(relpath, "salmon"):
            return True
    if stage_ids.intersection({"star_quant", "star_merge", "count2tpm", "tpm_matrix"}):
        if any(token in lower for token in ("02-star", "03-tpm", "count2tpm", "merge_star_count", "readspergene")) or _host._path_has_part_token(relpath, "star"):
            return True
    if "fastq_qc" in stage_ids and any(token in lower for token in ("01-qc", "03-fastp", "fastp")):
        return True
    return False

def _preview_excerpt(preview: str, *, max_lines: int = 3, max_chars: int = 240) -> str:
    excerpt = " | ".join(_host._first_nonempty_lines(preview, limit=max_lines))
    if len(excerpt) > max_chars:
        return excerpt[: max_chars - 3] + "..."
    return excerpt

def _investigation_target_path_matches(relpath: str, target: Dict[str, Any]) -> Tuple[List[str], List[str]]:
    lower = relpath.lower()
    basename = lower.rsplit("/", 1)[-1]
    if target.get("id") == "raw_data":
        if not _host._looks_like_raw_fastq_path(relpath):
            return [], []
        matched_patterns = [
            pattern
            for pattern in target.get("filename_patterns", [])
            if _pattern_matcher(pattern)(lower) or _pattern_matcher(pattern)(basename)
        ]
        return ["raw FASTQ-like filename"], _host._dedupe_terms(matched_patterns)
    matched_terms = [
        term
        for term in target.get("search_terms", [])
        if term.lower() not in _host._GENERIC_INVESTIGATION_TERMS and term.lower() in lower
    ]
    matched_patterns = [
        pattern
        for pattern in target.get("filename_patterns", [])
        if _pattern_matcher(pattern)(lower) or _pattern_matcher(pattern)(basename)
    ]

    if not matched_terms and target.get("id") == "tpm_matrix_ready" and any(token in basename for token in ("matrix", "expr", "expression", "tpm", "fpkm", "rpkm", "abundance")):
        matched_terms.append("matrix-like filename")
    if not matched_terms and target.get("id") == "feature_scoring" and any(token in basename for token in ("signature", "score", "ssgsea", "hallmark", "reactome", "kegg")):
        matched_terms.append("score-like filename")

    return _host._dedupe_terms(matched_terms), _host._dedupe_terms(matched_patterns)

def _investigation_content_target_ids(relpath: str, preview: str) -> List[str]:
    target_ids: List[str] = []
    lower = relpath.lower()
    excluded_tpm_keywords = ("signature", "ssgsea", "score", "cibersort", "estimate", "mcpcounter", "quantiseq", "epic", "ips", "bayesprism", "ligand", "receptor", "hla", "trust4", "tcr", "bcr", "cluster", "nmf")
    tpm_like_path_keywords = ("tpm", "fpkm", "rpkm", "expression", "expr", "abundance")

    if _host._looks_like_fastp_report(preview):
        target_ids.append("quality_control")
    if _host._looks_like_salmon_quant(preview):
        target_ids.append("salmon_quant_merge")
    if _host._looks_like_star_reads_per_gene(preview) or (
        _host._looks_like_count_matrix(preview) and not any(keyword in lower for keyword in tpm_like_path_keywords)
    ):
        target_ids.append("star_quant_merge")
    if _host._looks_like_tpm_like_expression_matrix(preview) and not any(keyword in lower for keyword in excluded_tpm_keywords):
        target_ids.append("tpm_matrix_ready")
    if _host._looks_like_signature_scoring(preview):
        target_ids.append("feature_scoring")
    if any(
        checker(preview)
        for checker in (
            _host._looks_like_cibersort_output,
            _host._looks_like_ips_output,
            _host._looks_like_estimate_output,
            _host._looks_like_mcpcounter_output,
            _host._looks_like_quantiseq_output,
            _host._looks_like_epic_output,
            _host._looks_like_bayesprism_output,
        )
    ):
        target_ids.append("immune_deconvolution")
    if _host._looks_like_ligand_receptor_output(preview):
        target_ids.append("ligand_receptor_analysis")
    if _host._looks_like_clustering_output(preview):
        target_ids.append("clustering")
    if _host._looks_like_hla_merged(preview) or _host._looks_like_spechla_result(preview):
        target_ids.append("hla_typing_summary")
    if _host._looks_like_trust4_output(preview):
        target_ids.append("tcr_bcr_summary")

    return _host._dedupe_terms(target_ids, limit=20)

def _candidate_external_hint_ids(relpath: str, preview: str) -> List[str]:
    preview_texts = {relpath: preview} if preview else {}
    matched_hint_ids: List[str] = []
    for hint in _host._EXTERNAL_ANALYSIS_HINTS:
        if _host._collect_stage_matches([relpath], hint.get("patterns", [])):
            matched_hint_ids.append(hint["id"])
            continue
        if preview_texts and _host._external_hint_content_matches(preview_texts, hint["id"]):
            matched_hint_ids.append(hint["id"])
    return _host._dedupe_terms(matched_hint_ids)

def _build_existing_result_finding(
    relpath: str,
    preview: str,
    target: Dict[str, Any],
    matched_terms: List[str],
    matched_patterns: List[str],
    matched_by_content: bool,
) -> Dict[str, Any]:
    spec_index = {spec["id"]: spec for spec in _host._FUNCTION_DETECTION_SPECS}
    matched_function_ids: List[str] = []
    confirmed_related_function_ids: List[str] = []

    preview_texts = {relpath: preview} if preview else {}
    for function_id in target.get("related_function_ids", []):
        spec = spec_index.get(function_id)
        if not spec:
            continue
        name_matches = _host._collect_function_name_matches([relpath], spec, ignore_context=True)
        content_matches = _host._collect_function_content_matches(preview_texts, spec, ignore_context=True) if preview_texts else []
        if name_matches or content_matches:
            matched_function_ids.append(function_id)
        if content_matches and _candidate_has_iobrpy_context(relpath, spec):
            confirmed_related_function_ids.append(function_id)

    external_hint_ids = _candidate_external_hint_ids(relpath, preview)
    if "hla_typing" in confirmed_related_function_ids and _host._has_native_hla_result_evidence([relpath], preview_texts):
        external_hint_ids = [hint for hint in external_hint_ids if hint != "external_hla"]
    external_hint_details = [
        detail
        for detail in (
            _host._external_hint_profile(relpath, preview, hint_id)
            for hint_id in external_hint_ids
        )
        if detail
    ]
    if target.get("bucket_hint") == "external_tool_results" or external_hint_ids:
        bucket_id = "external_tool_results"
        rationale = "Matched external-tool-like path or content patterns outside a native IOBRpy context."
    elif confirmed_related_function_ids:
        bucket_id = "content_compatible_results"
        rationale = f"Matched file structure and context for: {', '.join(confirmed_related_function_ids)}."
    else:
        bucket_id = "agent_inferred_existing_results"
        rationale = "Matched targeted search terms, filename patterns, or content signatures, but native IOBRpy confirmation is still incomplete."

    return {
        "target_id": target["id"],
        "target_label": target.get("label"),
        "target_label_zh": target.get("label_zh", target.get("label")),
        "bucket_id": bucket_id,
        "relpath": relpath,
        "matched_terms": matched_terms,
        "matched_patterns": matched_patterns,
        "matched_by_content": matched_by_content,
        "matched_function_ids": _host._dedupe_terms(matched_function_ids),
        "confirmed_related_function_ids": _host._dedupe_terms(confirmed_related_function_ids),
        "external_hint_ids": external_hint_ids,
        "external_hint_details": external_hint_details[:2],
        "preview_excerpt": _preview_excerpt(preview) if preview else "",
        "rationale": rationale,
    }

def _target_summary_rows(
    targets: List[Dict[str, Any]],
    findings: List[Dict[str, Any]],
) -> List[Dict[str, Any]]:
    rows: List[Dict[str, Any]] = []
    for target in targets:
        target_findings = [
            item
            for item in findings
            if item["target_id"] == target["id"]
            and _host._filter_item_specific_evidence(target["id"], [str(item.get("relpath", ""))])
        ]
        bucket_counts: Dict[str, int] = {}
        external_families: List[str] = []
        external_result_kind_labels: List[str] = []
        external_likely_tool_families: List[str] = []
        external_signal_labels: List[str] = []
        external_evidence_profiles: List[Dict[str, Any]] = []
        for item in target_findings:
            bucket_counts[item["bucket_id"]] = bucket_counts.get(item["bucket_id"], 0) + 1
            for detail in item.get("external_hint_details", []):
                if not isinstance(detail, dict):
                    continue
                if detail.get("analysis_family_label"):
                    external_families.append(str(detail.get("analysis_family_label")))
                if detail.get("result_kind_label"):
                    external_result_kind_labels.append(str(detail.get("result_kind_label")))
                external_likely_tool_families.extend(detail.get("likely_tool_families", []))
                external_signal_labels.extend(detail.get("matched_signal_labels", []))
                external_evidence_profiles.append(
                    {
                        "path": item.get("relpath"),
                        "analysis_family_label": detail.get("analysis_family_label"),
                        "confidence": detail.get("confidence"),
                        "result_kind_label": detail.get("result_kind_label"),
                        "preview_excerpt": item.get("preview_excerpt", ""),
                    }
                )
        rows.append(
            {
                "id": target["id"],
                "label": target.get("label"),
                "label_zh": target.get("label_zh", target.get("label")),
                "finding_count": len(target_findings),
                "bucket_counts": bucket_counts,
                "sample_paths": [item["relpath"] for item in target_findings[:3]],
                "external_result_families": _host._dedupe_terms(external_families, limit=4),
                "external_result_kind_labels": _host._dedupe_terms(external_result_kind_labels, limit=6),
                "external_likely_tool_families": _host._dedupe_terms(external_likely_tool_families, limit=6),
                "external_signal_labels": _host._dedupe_terms(external_signal_labels, limit=8),
                "external_evidence_profiles": external_evidence_profiles[:3],
            }
        )
    return rows

def investigate_existing_results(
    path: Path,
    payload: Dict[str, Any],
    *,
    auto_scan_retry_performed: bool = False,
    auto_triggered: bool = False,
    initial_limits: Optional[Dict[str, int]] = None,
    focus: Optional[Iterable[str]] = None,
    max_findings_per_target: int = 8,
    max_preview_files: int = 2500,
    max_files_scanned: int = 50000,
) -> Dict[str, Any]:
    fallback = payload.get("agent_fallback", {})
    targets = list(fallback.get("investigation_targets", []))
    result_buckets = list(fallback.get("result_buckets", _host._AGENT_FALLBACK_RESULT_BUCKETS))
    bucket_ids = [item["id"] for item in result_buckets]
    bucketed_findings: Dict[str, List[Dict[str, Any]]] = {bucket_id: [] for bucket_id in bucket_ids}
    if not payload.get("success"):
        return {
            "enabled": True,
            "recommended": False,
            "auto_scan_retry_performed": auto_scan_retry_performed,
            "result_buckets": result_buckets,
            "findings": [],
            "bucketed_findings": bucketed_findings,
            "target_summaries": [],
            "search_limits": {},
        }

    if auto_triggered:
        max_findings_per_target = min(max_findings_per_target, 5)
        max_preview_files = min(max_preview_files, 600 if (payload.get("scan", {}).get("focus_roots") or focus) else 900)
        max_files_scanned = min(max_files_scanned, 20000 if (payload.get("scan", {}).get("focus_roots") or focus) else 30000)

    search_max_depth = max(int(payload.get("scan", {}).get("max_depth", 0)), 16)
    findings: List[Dict[str, Any]] = []
    target_counts = {target["id"]: 0 for target in targets}
    finding_keys: Set[Tuple[str, str]] = set()
    files_scanned = 0
    preview_files = 0
    truncated = False

    root = path.resolve()
    requested = payload.get("requested_scan_limits", {}).get("focus", focus)
    focus_roots = _resolve_focus_roots(root, requested or payload.get("scan", {}).get("focus_roots", []))
    queue_entries: List[Tuple[Path, Path, int]] = []
    for focus_root in focus_roots:
        rel_dir = Path(str(focus_root))
        absolute_dir = root / rel_dir
        if absolute_dir.exists() and absolute_dir.is_dir():
            queue_entries.append((absolute_dir, rel_dir, len(rel_dir.parts)))
    # In an explicit investigation, inferred focus is a priority, not an
    # exclusion. A user-specified focus remains scoped to those branches.
    if not queue_entries or (not requested and not auto_triggered):
        queue_entries.append((root, Path(), 0))
    queue = deque(queue_entries)
    seen_dirs: Set[Path] = set()
    while queue:
        current_path, rel_dir, depth = queue.popleft()
        if current_path in seen_dirs:
            continue
        seen_dirs.add(current_path)
        try:
            with os.scandir(current_path) as iterator:
                entries = sorted(list(iterator), key=lambda item: item.name)
        except OSError:
            continue

        for entry in entries:
            relpath = Path(entry.name) if not rel_dir.parts else rel_dir / entry.name
            normalized_relpath = _host._normalize_relpath(relpath)
            try:
                entry_kind = _scan_entry_kind(entry)
            except OSError:
                continue
            if entry_kind is None:
                continue
            if entry_kind == "dir":
                if depth < search_max_depth:
                    queue.append((current_path / entry.name, relpath, depth + 1))
                continue
            if _host._helper_or_nonresult_file(normalized_relpath):
                continue

            files_scanned += 1
            if files_scanned > max_files_scanned:
                truncated = True
                break

            path_matches: Dict[str, Tuple[List[str], List[str]]] = {}
            for target in targets:
                if target_counts[target["id"]] >= max_findings_per_target:
                    continue
                matched_terms, matched_patterns = _investigation_target_path_matches(normalized_relpath, target)
                if matched_terms or matched_patterns:
                    path_matches[target["id"]] = (matched_terms, matched_patterns)

            preview = ""
            content_target_ids: List[str] = []
            if _host._is_text_like_result(normalized_relpath) and (path_matches or preview_files < max_preview_files):
                preview = _host._read_text_preview(root / normalized_relpath, max_chars=64000)
                if preview:
                    preview_files += 1
                    content_target_ids = [
                        target_id
                        for target_id in _investigation_content_target_ids(normalized_relpath, preview)
                        if target_id in target_counts and target_counts[target_id] < max_findings_per_target
                    ]

            for target_id in _host._dedupe_terms(list(path_matches.keys()) + content_target_ids, limit=100):
                if target_id == "tpm_matrix_ready" and target_id not in content_target_ids:
                    continue
                if target_counts.get(target_id, 0) >= max_findings_per_target:
                    continue
                if not _host._filter_item_specific_evidence(target_id, [normalized_relpath]):
                    continue
                key = (target_id, normalized_relpath)
                if key in finding_keys:
                    continue
                target = next((item for item in targets if item["id"] == target_id), None)
                if not target:
                    continue
                matched_terms, matched_patterns = path_matches.get(target_id, ([], []))
                finding = _build_existing_result_finding(
                    normalized_relpath,
                    preview,
                    target,
                    matched_terms,
                    matched_patterns,
                    target_id in content_target_ids,
                )
                bucketed_findings[finding["bucket_id"]].append(finding)
                findings.append(finding)
                target_counts[target_id] += 1
                finding_keys.add(key)

        if truncated:
            break

    target_summaries = _target_summary_rows(targets, findings)
    summary = {
        "total_findings": len(findings),
        "files_scanned": files_scanned,
        "preview_files": preview_files,
        "truncated": truncated,
        "bucket_counts": {bucket_id: len(bucketed_findings[bucket_id]) for bucket_id in bucket_ids},
    }
    return {
        "enabled": True,
        "recommended": bool(fallback.get("recommended")),
        "auto_scan_retry_performed": auto_scan_retry_performed,
        "initial_limits": initial_limits or {},
        "effective_scan_limits": {
            "max_depth": payload.get("scan", {}).get("max_depth"),
            "max_entries": payload.get("scan", {}).get("max_entries"),
        },
        "search_limits": {
            "search_max_depth": search_max_depth,
            "max_findings_per_target": max_findings_per_target,
            "max_preview_files": max_preview_files,
            "max_files_scanned": max_files_scanned,
            "focus_roots": focus_roots,
        },
        "result_buckets": result_buckets,
        "findings": findings,
        "bucketed_findings": bucketed_findings,
        "target_summaries": target_summaries,
        "summary": summary,
    }

def _ordered_labels(stage_ids: Iterable[str], stage_index: Dict[str, Dict[str, Any]], language: str = "en") -> List[str]:
    return [
        _host._localized_copy_value(_host._stage_copy(stage_id, stage_index), "label", language)
        for stage_id in _host._ordered_stage_ids(stage_ids)
        if stage_id in stage_index
    ]

def _aggregate_external_hint_profiles(
    hint: Dict[str, Any],
    matches: List[str],
    preview_texts: Optional[Dict[str, str]] = None,
) -> Dict[str, Any]:
    preview_texts = preview_texts or {}
    profiles: List[Dict[str, Any]] = []
    for relpath in matches[:8]:
        preview = preview_texts.get(relpath, "")
        profile = _host._external_hint_profile(
            relpath,
            preview,
            str(hint.get("id")),
            respect_native_context=True,
        )
        if profile:
            profiles.append(profile)

    inference_basis: List[str] = []
    matched_signal_ids: List[str] = []
    matched_signal_labels: List[str] = []
    likely_tool_families: List[str] = []
    result_kind_ids: List[str] = []
    result_kind_labels: List[str] = []
    confidence = "low"
    best_profile: Optional[Dict[str, Any]] = None

    for profile in profiles:
        inference_basis.extend(profile.get("inference_basis", []))
        matched_signal_ids.extend(profile.get("matched_signal_ids", []))
        matched_signal_labels.extend(profile.get("matched_signal_labels", []))
        likely_tool_families.extend(profile.get("likely_tool_families", []))
        if profile.get("result_kind_id"):
            result_kind_ids.append(str(profile.get("result_kind_id")))
        if profile.get("result_kind_label"):
            result_kind_labels.append(str(profile.get("result_kind_label")))
        profile_confidence = str(profile.get("confidence", "low"))
        if _host._EXTERNAL_HINT_CONFIDENCE_RANK.get(profile_confidence, 0) > _host._EXTERNAL_HINT_CONFIDENCE_RANK.get(confidence, 0):
            confidence = profile_confidence
            best_profile = profile
        elif best_profile is None:
            best_profile = profile

    if not best_profile and matches:
        generic_profile = _host._external_hint_profile(
            matches[0],
            "",
            str(hint.get("id")),
            respect_native_context=False,
        )
        if generic_profile:
            best_profile = generic_profile
            confidence = str(generic_profile.get("confidence", confidence))
            inference_basis.extend(generic_profile.get("inference_basis", []))
            likely_tool_families.extend(generic_profile.get("likely_tool_families", []))
            if generic_profile.get("result_kind_id"):
                result_kind_ids.append(str(generic_profile.get("result_kind_id")))
            if generic_profile.get("result_kind_label"):
                result_kind_labels.append(str(generic_profile.get("result_kind_label")))

    evidence_profiles = [
        {
            "path": item.get("path"),
            "confidence": item.get("confidence"),
            "result_kind_id": item.get("result_kind_id"),
            "result_kind_label": item.get("result_kind_label"),
            "matched_signal_labels": _host._dedupe_terms(item.get("matched_signal_labels", []), limit=4),
            "likely_tool_families": _host._dedupe_terms(item.get("likely_tool_families", []), limit=3),
            "preview_excerpt": item.get("preview_excerpt", ""),
        }
        for item in profiles[:4]
    ]

    return {
        "analysis_family_id": (best_profile or {}).get("analysis_family_id"),
        "analysis_family_label": (best_profile or {}).get("analysis_family_label"),
        "confidence": confidence,
        "inference_basis": _host._dedupe_terms(inference_basis, limit=8),
        "matched_signal_ids": _host._dedupe_terms(matched_signal_ids, limit=10),
        "matched_signal_labels": _host._dedupe_terms(matched_signal_labels, limit=10),
        "result_kind_ids": _host._dedupe_terms(result_kind_ids, limit=6),
        "result_kind_labels": _host._dedupe_terms(result_kind_labels, limit=6),
        "likely_tool_families": _host._dedupe_terms(likely_tool_families, limit=8),
        "family_summary": (
            (best_profile or {}).get("family_summary")
            or hint.get("description")
            or ""
        ),
        "evidence_profiles": evidence_profiles,
        "native_equivalence": "external_family_only",
    }

def _detect_external_analysis_hints(
    entries: Iterable[str],
    detected_stage_ids: Set[str],
    preview_texts: Optional[Dict[str, str]] = None,
    entry_matcher: Optional[Any] = None,
) -> List[Dict[str, Any]]:
    hints: List[Dict[str, Any]] = []
    skip_hla = _host._has_native_hla_result_evidence(entries, preview_texts)
    skip_tcr = "trust4" in detected_stage_ids

    for hint in _host._EXTERNAL_ANALYSIS_HINTS:
        if hint["id"] == "external_hla" and skip_hla:
            continue
        if hint["id"] == "external_tcr_bcr" and skip_tcr:
            continue
        matches = _host._collect_stage_matches(entries, hint["patterns"], matcher=entry_matcher)
        if hint["id"] == "external_tcr_bcr":
            matches = [
                match
                for match in matches
                if Path(match).name.lower().rstrip("/\\") not in {"07-tcrbcr", "tcrbcr", "trust4"}
            ]
        if preview_texts:
            matches = _host._dedupe_matches(matches + _host._external_hint_content_matches(preview_texts, hint["id"]))
        matches = _host._filter_external_hint_matches(matches, str(hint["id"]), preview_texts)
        if matches:
            aggregated = _aggregate_external_hint_profiles(hint, matches, preview_texts)
            hints.append(
                {
                    "id": hint["id"],
                    "label": hint["label"],
                    "description": hint["description"],
                    "evidence": matches,
                    "assume_iobrpy": False,
                    **aggregated,
                }
            )
    return hints
