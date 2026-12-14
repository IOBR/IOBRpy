"""Compact and structured MCP response projections.

Runtime hooks stay on the original module to preserve its public integration API.
"""

from __future__ import annotations

from typing import Any, Dict, List, Optional, Sequence, Tuple


def _limited_sequence(values: Any, *, limit: int) -> List[Any]:
    if not isinstance(values, list):
        return []
    return list(values[:limit])

def _trim_text(value: Any, *, limit: int = 280) -> Any:
    if not isinstance(value, str):
        return value
    text = value.strip()
    if len(text) <= limit:
        return text
    return f"{text[: max(limit - 3, 0)].rstrip()}..."

def _contains_cjk_text(value: Any) -> bool:
    return any("\u4e00" <= ch <= "\u9fff" for ch in str(value or ""))

def _response_language(value: Any, *, context: Any = "") -> str:
    raw = str(value or "").strip().lower().replace("_", "-")
    if raw in {"zh", "zh-cn", "zh-hans", "chinese", "cn"}:
        return "zh"
    if raw in {"en", "en-us", "english"}:
        return "en"
    if raw == "auto" and _contains_cjk_text(context):
        return "zh"
    return "en"

def _compact_parameter_cards_for_transport(items: Any, *, limit: int = 3) -> List[Dict[str, Any]]:
    compacted: List[Dict[str, Any]] = []
    if not isinstance(items, list):
        return compacted
    for item in items[:limit]:
        if isinstance(item, dict):
            card = {
                "parameter": item.get("parameter"),
                "display_name": item.get("display_name"),
                "description": _trim_text(item.get("description"), limit=160),
                "decision_type": item.get("decision_type"),
                "resource_sensitive": item.get("resource_sensitive"),
                "resource_probe_recommended": item.get("resource_probe_recommended"),
                "resource_probe_scope": item.get("resource_probe_scope"),
                "resource_probe_commands": _limited_sequence(item.get("resource_probe_commands"), limit=4),
                "natural_language_confirmation": _trim_text(
                    item.get("natural_language_confirmation"),
                    limit=120,
                ),
                "natural_language_confirmation_zh": _trim_text(
                    item.get("natural_language_confirmation_zh"),
                    limit=120,
                ),
            }
            compacted.append({key: value for key, value in card.items() if value not in (None, [], {})})
        elif isinstance(item, str):
            compacted.append({"parameter": item, "display_name": item})
    return compacted

def _compact_numbered_options_for_transport(items: Any, *, limit: int = 4) -> List[Dict[str, Any]]:
    compacted: List[Dict[str, Any]] = []
    if not isinstance(items, list):
        return compacted
    for item in items[:limit]:
        if not isinstance(item, dict):
            continue
        compacted.append(
            {
                "id": item.get("id"),
                "label": item.get("label"),
                "label_zh": item.get("label_zh"),
                "recommended": item.get("recommended"),
            }
        )
    return compacted

def _compact_concise_confirmation_prompts_for_transport(items: Any, *, limit: int = 2) -> List[Dict[str, Any]]:
    compacted: List[Dict[str, Any]] = []
    if not isinstance(items, list):
        return compacted
    for item in items[:limit]:
        if not isinstance(item, dict):
            continue
        compacted.append(
            {
                "id": item.get("id"),
                "style": item.get("style"),
                "brief_prompt": _trim_text(item.get("brief_prompt"), limit=140),
                "brief_prompt_zh": _trim_text(item.get("brief_prompt_zh"), limit=80),
                "numbered_options": _compact_numbered_options_for_transport(item.get("numbered_options"), limit=4),
                "recommended_default": _trim_text(item.get("recommended_default"), limit=120),
                "avoid_raw_flag_names": item.get("avoid_raw_flag_names"),
                "resource_probe_recommended": item.get("resource_probe_recommended"),
                "resource_probe_scope": item.get("resource_probe_scope"),
                "resource_probe_commands": _limited_sequence(item.get("resource_probe_commands"), limit=4),
            }
        )
    return compacted

def _compact_existing_input_candidates_for_transport(items: Any, *, limit: int = 4) -> List[Dict[str, Any]]:
    compacted: List[Dict[str, Any]] = []
    if not isinstance(items, list):
        return compacted
    for item in items[:limit]:
        if not isinstance(item, dict):
            continue
        compacted.append(
            {
                "source_id": item.get("source_id"),
                "source_label": item.get("source_label"),
                "label": item.get("label"),
                "why_it_matches": _trim_text(item.get("why_it_matches"), limit=180),
                "paths": _limited_sequence(item.get("paths"), limit=2),
                "preferred": item.get("preferred"),
                "needs_user_choice": item.get("needs_user_choice"),
                "selection_guidance": _trim_text(item.get("selection_guidance"), limit=260),
                "features_indexing_note": _trim_text(item.get("features_indexing_note"), limit=220),
                "suggested_id_column": item.get("suggested_id_column"),
            }
        )
    return compacted

def _compact_recovery_paths_for_transport(items: Any, *, limit: int = 1) -> List[Dict[str, Any]]:
    compacted: List[Dict[str, Any]] = []
    if not isinstance(items, list):
        return compacted
    for item in items[:limit]:
        if not isinstance(item, dict):
            continue
        steps: List[Dict[str, Any]] = []
        for step in item.get("steps", [])[:4]:
            if not isinstance(step, dict):
                continue
            steps.append(
                {
                    "command": step.get("command"),
                    "why": _trim_text(step.get("why"), limit=150),
                    "suggested_arguments": step.get("suggested_arguments"),
                    "expected_output": step.get("expected_output"),
                }
            )
        compacted.append(
            {
                "id": item.get("id"),
                "title": item.get("title"),
                "preferred": item.get("preferred"),
                "why_this_path_exists": _trim_text(item.get("why_this_path_exists"), limit=180),
                "detected_upstream_paths": _limited_sequence(item.get("detected_upstream_paths"), limit=2),
                "requires_confirmation": True,
                "input_scale": item.get("input_scale"),
                "existing_output_paths": item.get("existing_output_paths", []),
                "standardized_tpm_output": item.get("standardized_tpm_output"),
                "steps": steps,
            }
        )
    return compacted

def _compact_pre_execution_questions_for_transport(items: Any, *, limit: int = 2) -> List[Dict[str, Any]]:
    compacted: List[Dict[str, Any]] = []
    if not isinstance(items, list):
        return compacted
    for item in items[:limit]:
        if not isinstance(item, dict):
            continue
        compacted.append(
            {
                "id": item.get("id"),
                "question": _trim_text(item.get("question"), limit=160),
                "why_ask_now": _trim_text(item.get("why_ask_now"), limit=150),
                "recommended_default": _trim_text(item.get("recommended_default"), limit=120),
            }
        )
    return compacted

def _compact_command_card_for_transport(card: Dict[str, Any]) -> Dict[str, Any]:
    return {
        "command": card.get("command"),
        "category": card.get("category"),
        "priority": card.get("priority"),
        "summary": _trim_text(card.get("summary"), limit=160),
        "why_recommended": _trim_text(card.get("why_recommended"), limit=180),
        "required_inputs": _compact_parameter_cards_for_transport(card.get("required_inputs"), limit=3),
        "input_expectations": [_trim_text(item, limit=140) for item in _limited_sequence(card.get("input_expectations"), limit=2)],
        "expected_outputs": [_trim_text(item, limit=140) for item in _limited_sequence(card.get("expected_outputs"), limit=2)],
        "confirm_parameters": _compact_parameter_cards_for_transport(card.get("confirm_parameters"), limit=2),
        "important_optional_parameters": _compact_parameter_cards_for_transport(card.get("important_optional_parameters"), limit=2),
        "project_context_notes": [_trim_text(item, limit=150) for item in _limited_sequence(card.get("project_context_notes"), limit=2)],
        "existing_input_candidates": _compact_existing_input_candidates_for_transport(card.get("existing_input_candidates"), limit=4),
        "upstream_recovery_paths": _compact_recovery_paths_for_transport(card.get("upstream_recovery_paths"), limit=2),
        "detected_input_story": _trim_text(card.get("detected_input_story"), limit=180),
        "agent_reasoning_rules": [_trim_text(item, limit=150) for item in _limited_sequence(card.get("agent_reasoning_rules"), limit=4)],
        "execution_guardrails": [_trim_text(item, limit=150) for item in _limited_sequence(card.get("execution_guardrails"), limit=4)],
        "pre_execution_questions": _compact_pre_execution_questions_for_transport(card.get("pre_execution_questions"), limit=2),
        "concise_confirmation_prompts": _compact_concise_confirmation_prompts_for_transport(
            card.get("concise_confirmation_prompts"),
            limit=2,
        ),
        "mention_only_if_needed": card.get("mention_only_if_needed"),
        "relevance_trigger": card.get("relevance_trigger"),
    }

def _compact_command_guidance_bucket_for_transport(items: Any, *, limit: int) -> List[Dict[str, Any]]:
    compacted: List[Dict[str, Any]] = []
    if not isinstance(items, list):
        return compacted
    for item in items[:limit]:
        if not isinstance(item, dict):
            continue
        compacted.append(_compact_command_card_for_transport(item))
    return compacted

def _compact_reason_cards_for_transport(items: Any, *, limit: int = 2) -> List[Dict[str, Any]]:
    compacted: List[Dict[str, Any]] = []
    if not isinstance(items, list):
        return compacted
    for item in items[:limit]:
        if not isinstance(item, dict):
            continue
        compacted.append(
            {
                "id": item.get("id"),
                "detail": _trim_text(item.get("detail"), limit=150),
                "effect_on_recommendation": _trim_text(item.get("effect_on_recommendation"), limit=120),
            }
        )
    return compacted

def _compact_next_step_card_for_transport(card: Dict[str, Any]) -> Dict[str, Any]:
    base = {
        "id": card.get("id"),
        "kind": card.get("kind"),
        "priority": card.get("priority"),
        "posture": card.get("posture"),
        "title": card.get("title"),
        "why_this_is_recommended": _trim_text(card.get("why_this_is_recommended"), limit=180),
        "ranking_reasons": _compact_reason_cards_for_transport(card.get("ranking_reasons"), limit=2),
        "required_inputs": _compact_parameter_cards_for_transport(card.get("required_inputs"), limit=3),
        "input_expectations": [_trim_text(item, limit=140) for item in _limited_sequence(card.get("input_expectations"), limit=2)],
        "expected_result": _trim_text(card.get("expected_result"), limit=160),
        "confirm_parameters": _compact_parameter_cards_for_transport(card.get("confirm_parameters"), limit=2),
        "important_optional_parameters": _compact_parameter_cards_for_transport(card.get("important_optional_parameters"), limit=2),
        "existing_input_candidates": _compact_existing_input_candidates_for_transport(card.get("existing_input_candidates"), limit=4),
        "tradeoffs": [_trim_text(item, limit=140) for item in _limited_sequence(card.get("tradeoffs"), limit=2)],
        "when_not_to_choose": _trim_text(card.get("when_not_to_choose"), limit=150),
    }
    if card.get("kind") == "command":
        base.update(
            {
                "command": card.get("command"),
                "upstream_recovery_paths": _compact_recovery_paths_for_transport(card.get("upstream_recovery_paths"), limit=2),
                "detected_input_story": _trim_text(card.get("detected_input_story"), limit=180),
                "agent_reasoning_rules": [_trim_text(item, limit=150) for item in _limited_sequence(card.get("agent_reasoning_rules"), limit=4)],
                "execution_guardrails": [_trim_text(item, limit=150) for item in _limited_sequence(card.get("execution_guardrails"), limit=4)],
                "pre_execution_questions": _compact_pre_execution_questions_for_transport(card.get("pre_execution_questions"), limit=2),
                "concise_confirmation_prompts": _compact_concise_confirmation_prompts_for_transport(
                    card.get("concise_confirmation_prompts"),
                    limit=2,
                ),
                "project_context_notes": [_trim_text(item, limit=150) for item in _limited_sequence(card.get("project_context_notes"), limit=2)],
                "category": card.get("category"),
            }
        )
    return {key: value for key, value in base.items() if value not in (None, [], {})}

def _compact_next_step_cards_for_transport(items: Any, *, limit: int = 6) -> List[Dict[str, Any]]:
    compacted: List[Dict[str, Any]] = []
    if not isinstance(items, list):
        return compacted
    for item in items[:limit]:
        if not isinstance(item, dict):
            continue
        compacted.append(_compact_next_step_card_for_transport(item))
    return compacted

def _compact_decision_paths_for_transport(items: Any, *, limit: int = 4) -> List[Dict[str, Any]]:
    compacted: List[Dict[str, Any]] = []
    if not isinstance(items, list):
        return compacted
    for item in items[:limit]:
        if not isinstance(item, dict):
            continue
        compacted.append(
            {
                "id": item.get("id"),
                "label": item.get("label"),
                "why_this_path_exists": _trim_text(item.get("why_this_path_exists"), limit=160),
                "recommended_for_current_state": item.get("recommended_for_current_state"),
                "commands": _compact_command_guidance_bucket_for_transport(item.get("commands"), limit=2),
            }
        )
    return compacted

def _compact_directory_recognition_payload_for_transport(payload: Dict[str, Any]) -> Dict[str, Any]:
    layer1 = payload.get("layer_1_cli_scan", {})
    layer2 = payload.get("layer_2_llm_reasoning_surface", {})
    compacted = {
        "layer_1_cli_scan": {
            "owner": layer1.get("owner"),
            "current_stage": layer1.get("current_stage"),
            "current_label": layer1.get("current_label"),
            "current_stage_confidence": layer1.get("current_stage_confidence"),
            "scan_warning_present": layer1.get("scan_warning_present"),
            "agent_fallback_recommended": layer1.get("agent_fallback_recommended"),
            "existing_result_investigation_available": layer1.get("existing_result_investigation_available"),
        },
        "layer_2_llm_reasoning_surface": {
            "enabled": layer2.get("enabled"),
            "should_expand_reasoning": layer2.get("should_expand_reasoning"),
            "reason_details": _limited_sequence(layer2.get("reason_details"), limit=8),
            "evidence_samples": _limited_sequence(layer2.get("evidence_samples"), limit=4),
            "candidate_function_hypotheses": _compact_command_guidance_bucket_for_transport(
                layer2.get("candidate_function_hypotheses"),
                limit=8,
            ),
            "external_result_interpretation_hints": _limited_sequence(
                layer2.get("external_result_interpretation_hints"),
                limit=4,
            ),
            "suggested_user_questions": _limited_sequence(layer2.get("suggested_user_questions"), limit=8),
            "response_guidance": layer2.get("response_guidance"),
        },
    }
    return compacted

def _compact_current_state_assessment_for_transport(assessment: Dict[str, Any]) -> Dict[str, Any]:
    compacted = dict(assessment)
    compacted["completed_labels"] = _limited_sequence(compacted.get("completed_labels"), limit=5)
    compacted["partial_labels"] = _limited_sequence(compacted.get("partial_labels"), limit=4)
    compacted["pending_labels"] = _limited_sequence(compacted.get("pending_labels"), limit=4)
    compacted["external_labels"] = _limited_sequence(compacted.get("external_labels"), limit=3)
    compacted["reusable_path_examples"] = _limited_sequence(compacted.get("reusable_path_examples"), limit=3)
    compacted["profile_tags"] = _limited_sequence(compacted.get("profile_tags"), limit=6)
    compacted["default_posture_reason_ids"] = _limited_sequence(compacted.get("default_posture_reason_ids"), limit=6)
    compacted["summary_signals"] = _limited_sequence(compacted.get("summary_signals"), limit=8)
    return compacted

def _compact_next_step_reasoning_surface_for_transport(surface: Dict[str, Any]) -> Dict[str, Any]:
    compacted = dict(surface)
    compacted["ranking_criteria"] = _limited_sequence(compacted.get("ranking_criteria"), limit=6)
    compacted["option_ids_in_priority_order"] = _limited_sequence(compacted.get("option_ids_in_priority_order"), limit=8)
    return compacted

def _compact_concise_confirmation_plan_for_transport(plan: Dict[str, Any]) -> Dict[str, Any]:
    return {
        "prefer_brief_numbered_questions": plan.get("prefer_brief_numbered_questions"),
        "ask_at_most_this_many_items_first": plan.get("ask_at_most_this_many_items_first"),
        "opening": _trim_text(plan.get("opening"), limit=120),
        "opening_zh": _trim_text(plan.get("opening_zh"), limit=80),
        "items": _limited_sequence(plan.get("items"), limit=2),
    }

def _compact_recommendation_for_transport(recommendation_payload: Dict[str, Any]) -> Dict[str, Any]:
    recommendation = recommendation_payload.get("recommendation", {})
    if not isinstance(recommendation, dict):
        recommendation = {}
    return {
        "success": recommendation_payload.get("success"),
        "task": recommendation_payload.get("task"),
        "detected_input": recommendation_payload.get("detected_input"),
        "path_state": recommendation_payload.get("path_state"),
        "recommendation": {
            "recommended_command": recommendation.get("recommended_command"),
            "requires_clarification": recommendation.get("requires_clarification", False),
            "why": _trim_text(recommendation.get("why"), limit=180),
            "suggested_cli": recommendation.get("suggested_cli"),
            "preferred_cli": recommendation.get("suggested_cli") or recommendation.get("suggested_harness_cli"),
            "suggested_harness_cli": recommendation.get("suggested_harness_cli"),
            "missing_parameters": _limited_sequence(recommendation.get("missing_parameters"), limit=6),
            "confirm_parameters": _compact_parameter_cards_for_transport(recommendation.get("confirm_parameters"), limit=2),
            "important_optional_parameters": _compact_parameter_cards_for_transport(
                recommendation.get("important_optional_parameters"),
                limit=2,
            ),
            "notes": [_trim_text(item, limit=140) for item in _limited_sequence(recommendation.get("notes"), limit=3)],
        },
    }

def _compact_scan_payload(scan: Any) -> Dict[str, Any]:
    if not isinstance(scan, dict):
        return {}

    return {
        "stage_parents": scan.get("stage_parents"),
        "stage_parent_count": scan.get("stage_parent_count"),
        "unprobed_dir_count": scan.get("unprobed_dir_count"),
        "unreadable_dirs": scan.get("unreadable_dirs"),
        "unreadable_dir_count": scan.get("unreadable_dir_count"),
        "discovery_dir_count": scan.get("discovery_dir_count"),
        "bulk_discovery_dir_count": scan.get("bulk_discovery_dir_count"),
        "entry_count": scan.get("entry_count"),
        "truncated": scan.get("truncated"),
        "max_depth": scan.get("max_depth"),
        "max_entries": scan.get("max_entries"),
        "entry_limit_enabled": scan.get("entry_limit_enabled"),
        "entry_limit_hit": scan.get("entry_limit_hit"),
        "backlog_limit_hit": scan.get("backlog_limit_hit"),
        "unbounded_entry_scan": scan.get("unbounded_entry_scan"),
        "truncated_reason_ids": _limited_sequence(scan.get("truncated_reason_ids"), limit=8),
        "depth_limited_dir_count": scan.get("depth_limited_dir_count"),
        "depth_limited_dirs": _limited_sequence(scan.get("depth_limited_dirs"), limit=8),
        "strategy": scan.get("strategy"),
        "quick_skipped_generic_dir_count": scan.get("quick_skipped_generic_dir_count"),
        "sampled_bulk_stage_dir_count": scan.get("sampled_bulk_stage_dir_count"),
        "sampled_bulk_child_dir_count": scan.get("sampled_bulk_child_dir_count"),
        "sampled_bulk_file_count": scan.get("sampled_bulk_file_count"),
        "full_skipped_generic_dir_count": scan.get("full_skipped_generic_dir_count"),
        "focus_mode": scan.get("focus_mode"),
        "focus_roots": _limited_sequence(scan.get("focus_roots"), limit=16),
        "explicit_focus_roots": _limited_sequence(scan.get("explicit_focus_roots"), limit=16),
        "auto_focus_roots": _limited_sequence(scan.get("auto_focus_roots"), limit=16),
        "promoted_focus_root_count": scan.get("promoted_focus_root_count"),
        "generic_deep_scan_limit": scan.get("generic_deep_scan_limit"),
    }

def _compact_external_analysis_hints(hints: Any) -> List[Dict[str, Any]]:
    compacted: List[Dict[str, Any]] = []
    if not isinstance(hints, list):
        return compacted
    for item in hints[:8]:
        if not isinstance(item, dict):
            continue
        compacted.append(
            {
                "id": item.get("id"),
                "label": item.get("label"),
                "label_zh": item.get("label_zh"),
                "description": item.get("description"),
                "description_zh": item.get("description_zh"),
                "evidence": _limited_sequence(item.get("evidence"), limit=4),
                "analysis_family_id": item.get("analysis_family_id"),
                "analysis_family_label": item.get("analysis_family_label"),
                "confidence": item.get("confidence"),
                "inference_basis": _limited_sequence(item.get("inference_basis"), limit=4),
                "matched_signal_labels": _limited_sequence(item.get("matched_signal_labels"), limit=4),
                "result_kind_labels": _limited_sequence(item.get("result_kind_labels"), limit=3),
                "likely_tool_families": _limited_sequence(item.get("likely_tool_families"), limit=4),
                "family_summary": item.get("family_summary"),
                "evidence_profiles": [
                    {
                        "path": profile.get("path"),
                        "confidence": profile.get("confidence"),
                        "result_kind_label": profile.get("result_kind_label"),
                        "matched_signal_labels": _limited_sequence(profile.get("matched_signal_labels"), limit=3),
                    }
                    for profile in _limited_sequence(item.get("evidence_profiles"), limit=3)
                    if isinstance(profile, dict)
                ],
            }
        )
    return compacted

def _compact_function_detections(detections: Any) -> List[Dict[str, Any]]:
    compacted: List[Dict[str, Any]] = []
    if not isinstance(detections, list):
        return compacted
    for item in detections[:24]:
        if not isinstance(item, dict):
            continue
        compacted.append(
            {
                "id": item.get("id"),
                "label": item.get("label"),
                "label_zh": item.get("label_zh"),
                "status": item.get("status"),
                "result_source_id": item.get("result_source_id"),
                "status_label": item.get("status_label"),
                "status_label_zh": item.get("status_label_zh"),
                "stage_ids": _limited_sequence(item.get("stage_ids"), limit=8),
                "note": item.get("note"),
                "execution_provenance": item.get("execution_provenance"),
                "note_zh": item.get("note_zh"),
                "evidence": _limited_sequence(item.get("evidence"), limit=4),
            }
        )
    return compacted

def _compact_existing_result_investigation(investigation: Any) -> Optional[Dict[str, Any]]:
    if not isinstance(investigation, dict):
        return None

    target_summaries: List[Dict[str, Any]] = []
    for item in investigation.get("target_summaries", [])[:12]:
        if not isinstance(item, dict):
            continue
        target_summaries.append(
            {
                "id": item.get("id"),
                "label": item.get("label"),
                "label_zh": item.get("label_zh"),
                "finding_count": item.get("finding_count"),
                "bucket_counts": item.get("bucket_counts", {}),
                "sample_paths": _limited_sequence(item.get("sample_paths"), limit=4),
                "external_result_families": _limited_sequence(item.get("external_result_families"), limit=4),
                "external_result_kind_labels": _limited_sequence(item.get("external_result_kind_labels"), limit=4),
                "external_likely_tool_families": _limited_sequence(item.get("external_likely_tool_families"), limit=4),
                "external_signal_labels": _limited_sequence(item.get("external_signal_labels"), limit=5),
                "external_evidence_profiles": [
                    {
                        "path": profile.get("path"),
                        "analysis_family_label": profile.get("analysis_family_label"),
                        "confidence": profile.get("confidence"),
                        "result_kind_label": profile.get("result_kind_label"),
                    }
                    for profile in _limited_sequence(item.get("external_evidence_profiles"), limit=3)
                    if isinstance(profile, dict)
                ],
            }
        )

    compacted = {"target_summaries": target_summaries}
    if "summary" in investigation:
        compacted["summary"] = investigation.get("summary")
    if "summary_zh" in investigation:
        compacted["summary_zh"] = investigation.get("summary_zh")
    return compacted

def _compact_agent_fallback(agent_fallback: Any) -> Optional[Dict[str, Any]]:
    if not isinstance(agent_fallback, dict):
        return None

    investigation_targets: List[Dict[str, Any]] = []
    for item in agent_fallback.get("investigation_targets", [])[:12]:
        if not isinstance(item, dict):
            continue
        investigation_targets.append(
            {
                "id": item.get("id"),
                "label": item.get("label"),
                "label_zh": item.get("label_zh"),
                "why": item.get("why"),
                "why_zh": item.get("why_zh"),
                "sample_paths": _limited_sequence(item.get("sample_paths"), limit=4),
            }
        )

    return {
        "enabled": agent_fallback.get("enabled"),
        "recommended": agent_fallback.get("recommended"),
        "reason_ids": _limited_sequence(agent_fallback.get("reason_ids"), limit=8),
        "summary": agent_fallback.get("summary"),
        "summary_zh": agent_fallback.get("summary_zh"),
        "trigger_when": _limited_sequence(agent_fallback.get("trigger_when"), limit=6),
        "trigger_when_zh": _limited_sequence(agent_fallback.get("trigger_when_zh"), limit=6),
        "actions": _limited_sequence(agent_fallback.get("actions"), limit=8),
        "actions_zh": _limited_sequence(agent_fallback.get("actions_zh"), limit=8),
        "investigation_targets": investigation_targets,
    }

def _compact_workflow_checklist(checklist: Any) -> List[Dict[str, Any]]:
    compacted: List[Dict[str, Any]] = []
    if not isinstance(checklist, list):
        return compacted

    for item in checklist:
        if not isinstance(item, dict):
            continue
        compacted.append(
            {
                "id": item.get("id"),
                "marker": item.get("marker"),
                "label": item.get("label"),
                "label_zh": item.get("label_zh"),
                "text": item.get("text"),
                "text_zh": item.get("text_zh"),
                "details": item.get("details"),
                "details_zh": item.get("details_zh"),
                "checked": item.get("checked"),
                "status": item.get("status"),
                "result_source_id": item.get("result_source_id"),
                "status_label": item.get("status_label"),
                "status_label_zh": item.get("status_label_zh"),
                "result_source": item.get("result_source"),
                "result_source_label": item.get("result_source_label"),
                "result_source_label_zh": item.get("result_source_label_zh"),
                "investigation_applied": item.get("investigation_applied"),
                "evidence_paths": _limited_sequence(item.get("evidence_paths"), limit=6),
                "evidence_display_paths": _limited_sequence(item.get("evidence_display_paths"), limit=6),
                "raw_evidence_paths": _limited_sequence(item.get("raw_evidence_paths"), limit=6),
                "detected_column_value": item.get("detected_column_value"),
                "detected_column_value_zh": item.get("detected_column_value_zh"),
                "detected_column_source": item.get("detected_column_source"),
                "missing_items": _limited_sequence(item.get("missing_items"), limit=6),
                "missing_items_zh": _limited_sequence(item.get("missing_items_zh"), limit=6),
                "missing_column_value": item.get("missing_column_value"),
                "missing_column_value_zh": item.get("missing_column_value_zh"),
                "missing_column_source": item.get("missing_column_source"),
                "requires_llm_review": item.get("requires_llm_review"),
                "execution_provenance": item.get("execution_provenance"),
                "missing_items_need_confirmation": item.get("missing_items_need_confirmation"),
            }
        )
    return compacted

def _summary_workflow_checklist(checklist: Any, *, language: str = "en") -> List[Dict[str, Any]]:
    language = _response_language(language)
    compacted: List[Dict[str, Any]] = []
    if not isinstance(checklist, list):
        return compacted

    for item in checklist:
        if not isinstance(item, dict):
            continue
        if language == "zh":
            stage = item.get("label_zh") or item.get("label") or item.get("id")
            status_label = item.get("status_label_zh") or item.get("status_label")
            result_source_label = item.get("result_source_label_zh") or item.get("result_source_label")
            missing_items = _limited_sequence(item.get("missing_items_zh") or item.get("missing_items"), limit=4)
        else:
            stage = item.get("label") or item.get("label_zh") or item.get("id")
            status_label = item.get("status_label") or item.get("status_label_zh")
            result_source_label = item.get("result_source_label") or item.get("result_source_label_zh")
            missing_items = _limited_sequence(item.get("missing_items") or item.get("missing_items_zh"), limit=4)
        evidence_paths = _limited_sequence(
            item.get("evidence_display_paths")
            or item.get("evidence_paths")
            or item.get("raw_evidence_paths"),
            limit=2,
        )
        compacted.append(
            {
                key: value
                for key, value in {
                    "id": item.get("id"),
                    "marker": item.get("marker"),
                    "status": item.get("status"),
                    "result_source_id": item.get("result_source_id"),
                    "status_label": status_label,
                    "stage": stage,
                    "result_source": item.get("result_source"),
                    "result_source_label": result_source_label,
                    "evidence_display_paths": evidence_paths,
                    "missing_items": missing_items,
                    "requires_llm_review": item.get("requires_llm_review"),
                    "execution_provenance": item.get("execution_provenance"),
                    "missing_items_need_confirmation": item.get("missing_items_need_confirmation"),
                }.items()
                if value not in (None, [], {})
            }
        )
    return compacted

def _compact_roadmap_payload(roadmap: Any) -> Optional[Dict[str, Any]]:
    if not isinstance(roadmap, dict):
        return None
    return {
        "title": roadmap.get("title"),
        "url": roadmap.get("url"),
        "local_doc": roadmap.get("local_doc"),
        "current_node": roadmap.get("current_node"),
        "next_nodes": _limited_sequence(roadmap.get("next_nodes"), limit=8),
        "position_summary": roadmap.get("position_summary"),
        "position_summary_zh": roadmap.get("position_summary_zh"),
    }

def _compact_agent_rendering_hints(hints: Any) -> Optional[Dict[str, Any]]:
    if not isinstance(hints, dict):
        return None
    compacted = {
        "confirm_scan_mode_before_first_map": hints.get("confirm_scan_mode_before_first_map"),
        "default_scan_mode_for_path_requests": hints.get("default_scan_mode_for_path_requests"),
        "always_use_full_scan_for_path_requests": hints.get("always_use_full_scan_for_path_requests"),
        "do_not_ask_user_to_choose_scan_mode": hints.get("do_not_ask_user_to_choose_scan_mode"),
        "quick_scan_deprecated_for_agent_use": hints.get("quick_scan_deprecated_for_agent_use"),
        "wait_for_scan_mode_answer_before_first_map": hints.get("wait_for_scan_mode_answer_before_first_map"),
        "do_not_start_quick_scan_while_awaiting_scan_mode_choice": hints.get(
            "do_not_start_quick_scan_while_awaiting_scan_mode_choice"
        ),
        "quick_planning_scan_only_after_user_selects_full_scan": hints.get(
            "quick_planning_scan_only_after_user_selects_full_scan"
        ),
        "run_quick_planning_scan_before_full_scan": hints.get("run_quick_planning_scan_before_full_scan"),
        "use_focus_roots_from_quick_scan_when_available": hints.get(
            "use_focus_roots_from_quick_scan_when_available"
        ),
        "preferred_map_command": hints.get("preferred_map_command"),
        "path_specific_recommended_deep_map_command": hints.get("path_specific_recommended_deep_map_command"),
        "path_specific_recommended_deep_map_command_uses_unbounded_entries": hints.get(
            "path_specific_recommended_deep_map_command_uses_unbounded_entries"
        ),
        "scan_retry_command": hints.get("scan_retry_command"),
        "scan_retry_limits": hints.get("scan_retry_limits"),
        "preferred_checklist_table_field": hints.get("preferred_checklist_table_field"),
        "preferred_checklist_table_field_zh": hints.get("preferred_checklist_table_field_zh"),
        "render_decision_boundary_table_immediately_after_checklist": hints.get(
            "render_decision_boundary_table_immediately_after_checklist"
        ),
        "preferred_checklist_report_field": hints.get("preferred_checklist_report_field"),
        "preferred_checklist_report_field_zh": hints.get("preferred_checklist_report_field_zh"),
        "preferred_checklist_lines_field": hints.get("preferred_checklist_lines_field"),
        "preferred_checklist_lines_field_zh": hints.get("preferred_checklist_lines_field_zh"),
        "preferred_rendering_field_order": hints.get("preferred_rendering_field_order"),
        "preferred_rendering_field_order_zh": hints.get("preferred_rendering_field_order_zh"),
        "use_compact_default_user_facing_checklist_when_present": hints.get(
            "use_compact_default_user_facing_checklist_when_present"
        ),
        "reuse_prebuilt_checklist_table_verbatim": hints.get("reuse_prebuilt_checklist_table_verbatim"),
        "do_not_replace_prebuilt_table_with_custom_summary_table": hints.get(
            "do_not_replace_prebuilt_table_with_custom_summary_table"
        ),
        "do_not_rebuild_checklist_from_deconvolution_methods": hints.get(
            "do_not_rebuild_checklist_from_deconvolution_methods"
        ),
        "workflow_checklist_missing_items_are_authoritative": hints.get(
            "workflow_checklist_missing_items_are_authoritative"
        ),
        "review_partial_rows_before_presenting": hints.get("review_partial_rows_before_presenting"),
        "partial_rows_must_list_missing_or_unconfirmed_items": hints.get("partial_rows_must_list_missing_or_unconfirmed_items"),
        "do_not_use_default_bundle_missing_labels_for_checklist_missing_column": hints.get(
            "do_not_use_default_bundle_missing_labels_for_checklist_missing_column"
        ),
        "immune_deconvolution_missing_column_source": hints.get("immune_deconvolution_missing_column_source"),
        "deconvolution_methods_missing_labels_include_bayesprism": hints.get(
            "deconvolution_methods_missing_labels_include_bayesprism"
        ),
        "default_bundle_missing_labels_are_only_for_tme_profile_or_runall_scope": hints.get(
            "default_bundle_missing_labels_are_only_for_tme_profile_or_runall_scope"
        ),
        "bayesprism_is_deconvolution_but_standalone_optional": hints.get(
            "bayesprism_is_deconvolution_but_standalone_optional"
        ),
        "bayesprism_missing_display_en": hints.get("bayesprism_missing_display_en"),
        "bayesprism_missing_display_zh": hints.get("bayesprism_missing_display_zh"),
        "prefer_missing_downstream_analysis_suggestions": hints.get(
            "prefer_missing_downstream_analysis_suggestions"
        ),
        "use_missing_downstream_analysis_suggestions_after_checklist": hints.get(
            "use_missing_downstream_analysis_suggestions_after_checklist"
        ),
        "do_not_omit_bayesprism_from_recommendations_when_missing": hints.get(
            "do_not_omit_bayesprism_from_recommendations_when_missing"
        ),
        "use_suggested_command_details_for_parameter_prompts": hints.get(
            "use_suggested_command_details_for_parameter_prompts"
        ),
        "suggested_command_details_include_prompt_en_and_prompt_zh": hints.get(
            "suggested_command_details_include_prompt_en_and_prompt_zh"
        ),
        "missing_downstream_suggestions_include_reason_en_and_reason_zh": hints.get(
            "missing_downstream_suggestions_include_reason_en_and_reason_zh"
        ),
        "show_parameter_placeholders_in_natural_language": hints.get(
            "show_parameter_placeholders_in_natural_language"
        ),
        "parameter_hints_source": hints.get("parameter_hints_source"),
        "parameter_source_of_truth": hints.get("parameter_source_of_truth"),
        "do_not_drop_pending_rows_or_missing_columns": hints.get("do_not_drop_pending_rows_or_missing_columns"),
        "do_not_shell_parse_mcp_tool_results": hints.get("do_not_shell_parse_mcp_tool_results"),
        "do_not_read_client_tool_result_files_for_rendering": hints.get(
            "do_not_read_client_tool_result_files_for_rendering"
        ),
        "do_not_request_user_approval_for_json_extraction_commands": hints.get(
            "do_not_request_user_approval_for_json_extraction_commands"
        ),
        "no_extra_confirmation_for_reading_map_payload": hints.get("no_extra_confirmation_for_reading_map_payload"),
        "confirmation_prompts_should_describe_intent_not_raw_command": hints.get(
            "confirmation_prompts_should_describe_intent_not_raw_command"
        ),
        "approval_prompt_style": hints.get("approval_prompt_style"),
        "approval_prompt_example_en": hints.get("approval_prompt_example_en"),
        "approval_prompt_example_zh": hints.get("approval_prompt_example_zh"),
    }
    return {key: value for key, value in compacted.items() if value is not None}

def _compact_recommended_action(action: Any) -> Optional[Dict[str, Any]]:
    if not isinstance(action, dict):
        return None
    return {
        "id": action.get("id"),
        "label": action.get("label"),
        "label_zh": action.get("label_zh"),
        "why": action.get("why"),
        "explanation": action.get("explanation"),
        "explanation_zh": action.get("explanation_zh"),
        "suggested_commands": _limited_sequence(action.get("suggested_commands"), limit=12),
        "suggested_command_details": _compact_suggested_command_details(
            action.get("suggested_command_details"),
            limit=12,
        ),
    }

def _summary_recommended_action(action: Any) -> Optional[Dict[str, Any]]:
    if not isinstance(action, dict):
        return None
    return {
        key: value
        for key, value in {
            "id": action.get("id"),
            "label": action.get("label"),
            "label_zh": action.get("label_zh"),
            "explanation": _trim_text(action.get("explanation") or action.get("why"), limit=220),
            "explanation_zh": _trim_text(action.get("explanation_zh"), limit=220),
            "suggested_commands": _limited_sequence(action.get("suggested_commands"), limit=3),
        }.items()
        if value not in (None, [], {})
    }

def _compact_deconvolution_methods(methods: Any) -> Any:
    if not isinstance(methods, dict):
        return methods
    evidence: Dict[str, List[Any]] = {}
    for key, value in methods.get("evidence", {}).items():
        evidence[str(key)] = _limited_sequence(value, limit=3)
    compacted = dict(methods)
    if evidence:
        compacted["evidence"] = evidence
    for key in (
        "detected_ids",
        "detected_labels",
        "missing_ids",
        "missing_labels",
        "default_bundle_ids",
        "default_bundle_detected_ids",
        "default_bundle_detected_labels",
        "default_bundle_missing_ids",
        "default_bundle_missing_labels",
        "optional_ids",
        "optional_labels",
        "optional_detected_ids",
        "optional_detected_labels",
        "optional_missing_ids",
        "optional_missing_labels",
        "inferred_from_wrapper_ids",
    ):
        compacted[key] = _limited_sequence(compacted.get(key), limit=12)
    return compacted

def _compact_agent_parameter_hints(items: Any, *, limit: int = 10) -> List[Dict[str, Any]]:
    compacted: List[Dict[str, Any]] = []
    if not isinstance(items, list):
        return compacted
    for item in items[:limit]:
        if not isinstance(item, dict):
            continue
        compacted.append(
            {
                key: value
                for key, value in {
                    "name": item.get("name"),
                    "flag": item.get("flag"),
                    "required": item.get("required"),
                    "type": item.get("type"),
                    "placeholder": item.get("placeholder"),
                    "prompt_zh": _trim_text(item.get("prompt_zh"), limit=120),
                    "prompt_en": _trim_text(item.get("prompt_en"), limit=120),
                    "choices": _limited_sequence(item.get("choices"), limit=8),
                    "default": item.get("default"),
                    "resource_sensitive": item.get("resource_sensitive"),
                    "contextual_placeholders": _limited_sequence(item.get("contextual_placeholders"), limit=4),
                }.items()
                if value not in (None, [], {})
            }
        )
    return compacted

def _compact_suggested_command_details(
    items: Any,
    *,
    limit: int = 12,
    include_command_template: bool = True,
    include_parameter_hints: bool = True,
    parameter_hint_limit: int = 10,
) -> List[Dict[str, Any]]:
    compacted: List[Dict[str, Any]] = []
    if not isinstance(items, list):
        return compacted
    for item in items[:limit]:
        if not isinstance(item, dict):
            continue
        compacted.append(
            {
                key: value
                for key, value in {
                    "command_id": item.get("command_id"),
                    "command": item.get("command"),
                    "command_template": item.get("command_template") if include_command_template else None,
                    "summary": _trim_text(item.get("summary"), limit=180),
                    "summary_zh": _trim_text(item.get("summary_zh"), limit=180),
                    "parameter_hints": (
                        _compact_agent_parameter_hints(item.get("parameter_hints"), limit=parameter_hint_limit)
                        if include_parameter_hints
                        else None
                    ),
                    "parameter_groups": (
                        _limited_sequence(item.get("parameter_groups"), limit=4)
                        if include_parameter_hints
                        else None
                    ),
                    "parameter_source": item.get("parameter_source") if include_parameter_hints else None,
                    "agent_hint_source": item.get("agent_hint_source") if include_parameter_hints else None,
                }.items()
                if value not in (None, [], {})
            }
        )
    return compacted

def _compact_missing_downstream_suggestions(
    items: Any,
    *,
    limit: int = 12,
    include_command_details: bool = True,
) -> List[Dict[str, Any]]:
    compacted: List[Dict[str, Any]] = []
    if not isinstance(items, list):
        return compacted
    for item in items[:limit]:
        if not isinstance(item, dict):
            continue
        compacted.append(
            {
                key: value
                for key, value in {
                    "id": item.get("id"),
                    "command_id": item.get("command_id"),
                    "label": item.get("label"),
                    "label_zh": item.get("label_zh"),
                    "reason": _trim_text(item.get("reason"), limit=220),
                    "reason_zh": _trim_text(item.get("reason_zh"), limit=220),
                    "missing_analysis_ids": _limited_sequence(item.get("missing_analysis_ids"), limit=12),
                    "missing_analysis_labels": _limited_sequence(item.get("missing_analysis_labels"), limit=12),
                    "missing_analysis_labels_zh": _limited_sequence(
                        item.get("missing_analysis_labels_zh"),
                        limit=12,
                    ),
                    "suggested_commands": _limited_sequence(item.get("suggested_commands"), limit=4),
                    "suggested_command_details": (
                        _compact_suggested_command_details(
                            item.get("suggested_command_details"),
                            limit=2,
                            include_command_template=False,
                            include_parameter_hints=False,
                        )
                        if include_command_details
                        else None
                    ),
                    "notes": _limited_sequence(item.get("notes"), limit=4),
                    "notes_zh": _limited_sequence(item.get("notes_zh"), limit=4),
                }.items()
                if value not in (None, [], {})
            }
        )
    return compacted

def _compact_scenario_payload(scenario: Any) -> Optional[Dict[str, Any]]:
    if not isinstance(scenario, dict):
        return None

    choice_details: List[Dict[str, Any]] = []
    for item in scenario.get("choice_details", [])[:6]:
        if not isinstance(item, dict):
            continue
        choice_details.append(
            {
                "id": item.get("id"),
                "label": item.get("label"),
                "label_zh": item.get("label_zh"),
                "when_to_choose": item.get("when_to_choose"),
                "when_to_choose_zh": item.get("when_to_choose_zh"),
                "suggested_commands": _limited_sequence(item.get("suggested_commands"), limit=12),
                "suggested_command_details": _compact_suggested_command_details(
                    item.get("suggested_command_details"),
                    limit=12,
                ),
            }
        )

    return {
        "id": scenario.get("id"),
        "summary": scenario.get("summary"),
        "summary_zh": scenario.get("summary_zh"),
        "communication_goals": _limited_sequence(scenario.get("communication_goals"), limit=8),
        "required_user_decisions": _limited_sequence(scenario.get("required_user_decisions"), limit=8),
        "recommended_choice": scenario.get("recommended_choice"),
        "choice_details": choice_details,
    }

def _summary_scenario_payload(scenario: Any) -> Optional[Dict[str, Any]]:
    if not isinstance(scenario, dict):
        return None

    choice_details: List[Dict[str, Any]] = []
    for item in scenario.get("choice_details", [])[:4]:
        if not isinstance(item, dict):
            continue
        choice_details.append(
            {
                key: value
                for key, value in {
                    "id": item.get("id"),
                    "label": item.get("label"),
                    "label_zh": item.get("label_zh"),
                    "when_to_choose": _trim_text(item.get("when_to_choose"), limit=180),
                    "when_to_choose_zh": _trim_text(item.get("when_to_choose_zh"), limit=180),
                }.items()
                if value not in (None, [], {})
            }
        )

    return {
        key: value
        for key, value in {
            "id": scenario.get("id"),
            "summary": _trim_text(scenario.get("summary"), limit=260),
            "summary_zh": _trim_text(scenario.get("summary_zh"), limit=260),
            "recommended_choice": scenario.get("recommended_choice"),
            "choice_details": choice_details,
        }.items()
        if value not in (None, [], {})
    }

def _default_user_facing_checklist(payload: Dict[str, Any], *, zh: bool) -> Tuple[Optional[str], Optional[str]]:
    text_fields = (
        ["workflow_checklist_table_zh", "workflow_checklist_report_zh"]
        if zh
        else ["workflow_checklist_table", "workflow_checklist_report"]
    )
    for field in text_fields:
        value = payload.get(field)
        if isinstance(value, str) and value.strip():
            return field, value

    lines_field = "workflow_checklist_lines_zh" if zh else "workflow_checklist_lines"
    lines = payload.get(lines_field)
    if isinstance(lines, list) and lines:
        rendered = "\n".join(str(line) for line in lines if line is not None).strip()
        if rendered:
            return lines_field, rendered
    return None, None

def _summary_map_payload_for_transport(payload: Dict[str, Any], *, language: str = "en") -> Dict[str, Any]:
    language = _response_language(language)
    zh_table = payload.get("workflow_checklist_table_zh") or payload.get("default_user_facing_checklist_zh")
    en_table = payload.get("workflow_checklist_table") or payload.get("default_user_facing_checklist")
    if language == "zh":
        default_checklist = zh_table or en_table
        default_checklist_field = "workflow_checklist_table_zh" if zh_table else "workflow_checklist_table"
        default_checklist_language = "zh" if zh_table else "en"
    else:
        default_checklist = en_table or zh_table
        default_checklist_field = "workflow_checklist_table" if en_table else "workflow_checklist_table_zh"
        default_checklist_language = "en" if en_table else "zh"
    scenario = _summary_scenario_payload(payload.get("scenario"))
    compacted: Dict[str, Any] = {
        "success": payload.get("success"),
        "path": payload.get("path"),
        "path_kind": payload.get("path_kind"),
        "current_stage": payload.get("current_stage"),
        "current_label": payload.get("current_label"),
        "current_label_zh": payload.get("current_label_zh"),
        "current_stage_confidence": payload.get("current_stage_confidence"),
        "scan": _compact_scan_payload(payload.get("scan")),
        "scan_warning": payload.get("scan_warning"),
        "scan_warning_zh": payload.get("scan_warning_zh"),
        "input_review_reason": payload.get("input_review_reason"),
        "input_review_reason_zh": payload.get("input_review_reason_zh"),
        "scan_note": payload.get("scan_note"),
        "scan_note_zh": payload.get("scan_note_zh"),
        "auto_scan_retry_performed": payload.get("auto_scan_retry_performed"),
        "auto_investigate_existing_performed": payload.get("auto_investigate_existing_performed"),
        "retry_exhausted": payload.get("retry_exhausted"),
        "inferred_stages": payload.get("inferred_stages"),
        "scan_retry_recommended": payload.get("scan_retry_recommended"),
        "scan_retry_command": payload.get("scan_retry_command"),
        "default_user_facing_checklist": default_checklist,
        "default_user_facing_checklist_field": default_checklist_field,
        "default_user_facing_checklist_language": default_checklist_language,
        "decision_boundary_table": payload.get(
            "decision_boundary_table_zh" if language == "zh" else "decision_boundary_table"
        ),
        "default_user_facing_checklist_format": "markdown_table",
        "available_checklist_languages": [
            lang
            for lang, table in (("en", en_table), ("zh", zh_table))
            if isinstance(table, str) and table.strip()
        ],
        "workflow_checklist_title": payload.get("workflow_checklist_title"),
        "workflow_checklist_title_zh": payload.get("workflow_checklist_title_zh"),
        "workflow_checklist_authoritative_for_missing_items": not payload.get("checklist_review_items") and payload.get("agent_rendering_hints", {}).get("workflow_checklist_missing_items_are_authoritative", True),
        "checklist_review_items": payload.get("checklist_review_items", []),
        "unresolved_result_candidates": _limited_sequence(payload.get("unresolved_result_candidates"), limit=12),
        "do_not_rebuild_checklist_from_deconvolution_methods": True,
        "recommended_action": _summary_recommended_action(payload.get("recommended_action")),
        "missing_downstream_analysis_suggestions": _compact_missing_downstream_suggestions(
            payload.get("missing_downstream_analysis_suggestions"),
            limit=8,
            include_command_details=False,
        ),
        "scenario": scenario,
        "response_guidance": {
            "render_default_user_facing_checklist_directly": True,
            "render_decision_boundary_table_immediately_after_checklist": True,
            "do_not_read_tool_result_files_for_checklist": True,
            "do_not_shell_parse_mcp_json": True,
            "request_structured_detail_only_for_debug_or_command_planning": True,
            "keep_prebuilt_table_layout_even_for_tall_rows": True,
            "do_not_convert_prebuilt_table_to_field_list": True,
            "default_user_facing_checklist_format": "markdown_table",
            "do_not_convert_prebuilt_markdown_table_to_ascii_box_table": True,
            "preserve_absolute_evidence_paths_in_checklist": True,
            "prefer_line_breaks_between_multiple_evidence_paths": True,
            "immune_deconvolution_multiline_spacing": "double_break",
            "do_not_collapse_multiline_evidence_paths_inside_table_cells": True,
            "multi_value_cell_visible_fallback_separator": "•",
            "do_not_shorten_detected_paths_in_tables": True,
            "do_not_use_zh_checklist_fields_in_english_rendering": True,
            "immune_deconvolution_detected_column_source": "workflow_checklist[].evidence_display_paths",
            "immune_deconvolution_missing_column_source_en": "workflow_checklist[].missing_column_value",
            "immune_deconvolution_missing_column_source_zh": "workflow_checklist[].missing_column_value_zh",
            "tpm_matrix_detected_column_source": "workflow_checklist[].evidence_display_paths",
            "do_not_borrow_feature_scoring_outputs_for_tpm_matrix_row": True,
            "if_rebuilding_table_use_evidence_display_paths_not_deconvolution_method_labels": True,
            "use_detected_and_missing_column_value_fields_when_rebuilding_table": True,
            "if_html_line_breaks_are_stripped_keep_visible_cell_separator": True,
        },
        "next_steps": [
            "Render default_user_facing_checklist directly; do not read client tool-results files.",
            "After the checklist, leave a blank line and show decision_boundary_table before any summary or options.",
            "Request response_detail=structured only for debug or command-planning details.",
        ],
    }
    return {key: value for key, value in compacted.items() if value not in (None, [], {})}

def _compact_map_payload_for_transport(
    payload: Dict[str, Any],
    *,
    detail: str = "summary",
    language: str = "en",
) -> Dict[str, Any]:
    if detail == "structured":
        return _structured_map_payload_for_transport(payload)
    return _summary_map_payload_for_transport(payload, language=language)

def _structured_map_payload_for_transport(payload: Dict[str, Any]) -> Dict[str, Any]:
    default_checklist_field, default_checklist = _default_user_facing_checklist(payload, zh=False)
    default_checklist_field_zh, default_checklist_zh = _default_user_facing_checklist(payload, zh=True)
    compacted: Dict[str, Any] = {
        "success": payload.get("success"),
        "path": payload.get("path"),
        "path_kind": payload.get("path_kind"),
        "default_user_facing_checklist": default_checklist,
        "default_user_facing_checklist_field": default_checklist_field,
        "default_user_facing_checklist_zh": default_checklist_zh,
        "default_user_facing_checklist_field_zh": default_checklist_field_zh,
        "scan": _compact_scan_payload(payload.get("scan")),
        "scan_warning": payload.get("scan_warning"),
        "scan_warning_zh": payload.get("scan_warning_zh"),
        "input_review_reason": payload.get("input_review_reason"),
        "input_review_reason_zh": payload.get("input_review_reason_zh"),
        "scan_note": payload.get("scan_note"),
        "scan_note_zh": payload.get("scan_note_zh"),
        "auto_scan_retry_performed": payload.get("auto_scan_retry_performed"),
        "auto_investigate_existing_performed": payload.get("auto_investigate_existing_performed"),
        "retry_exhausted": payload.get("retry_exhausted"),
        "inferred_stages": payload.get("inferred_stages"),
        "scan_retry_recommended": payload.get("scan_retry_recommended"),
        "scan_retry_command": payload.get("scan_retry_command"),
        "scan_retry_limits": payload.get("scan_retry_limits"),
        "current_stage": payload.get("current_stage"),
        "current_label": payload.get("current_label"),
        "current_label_zh": payload.get("current_label_zh"),
        "current_stage_confidence": payload.get("current_stage_confidence"),
        "completed_stages": _limited_sequence(payload.get("completed_stages"), limit=24),
        "completed_stage_labels": _limited_sequence(payload.get("completed_stage_labels"), limit=24),
        "completed_stage_labels_zh": _limited_sequence(payload.get("completed_stage_labels_zh"), limit=24),
        "completed_stage_summaries": _limited_sequence(payload.get("completed_stage_summaries"), limit=16),
        "next_stages": _limited_sequence(payload.get("next_stages"), limit=12),
        "next_stage_labels": _limited_sequence(payload.get("next_stage_labels"), limit=12),
        "next_stage_labels_zh": _limited_sequence(payload.get("next_stage_labels_zh"), limit=12),
        "next_step_summaries": _limited_sequence(payload.get("next_step_summaries"), limit=12),
        "resume_recommended": payload.get("resume_recommended"),
        "rerun_recommended": payload.get("rerun_recommended"),
        "decision_prompt": payload.get("decision_prompt"),
        "recommended_action": _compact_recommended_action(payload.get("recommended_action")),
        "missing_downstream_analysis_suggestions": _compact_missing_downstream_suggestions(
            payload.get("missing_downstream_analysis_suggestions")
        ),
        "suggested_command_details": _compact_suggested_command_details(payload.get("suggested_command_details")),
        "scenario": _compact_scenario_payload(payload.get("scenario")),
        "external_analysis_hints": _compact_external_analysis_hints(payload.get("external_analysis_hints")),
        "deconvolution_methods": _compact_deconvolution_methods(payload.get("deconvolution_methods")),
        "function_detections": _compact_function_detections(payload.get("function_detections")),
        "unresolved_result_candidates": _limited_sequence(payload.get("unresolved_result_candidates"), limit=12),
        "detected_functions": _limited_sequence(payload.get("detected_functions"), limit=24),
        "reusable_result_functions": _limited_sequence(payload.get("reusable_result_functions"), limit=24),
        "likely_iobrpy_functions": _limited_sequence(payload.get("likely_iobrpy_functions"), limit=24),
        "content_verified_functions": _limited_sequence(payload.get("content_verified_functions"), limit=24),
        "agent_fallback": _compact_agent_fallback(payload.get("agent_fallback")),
        "existing_result_investigation": _compact_existing_result_investigation(
            payload.get("existing_result_investigation")
        ),
        "existing_result_investigation_applied": payload.get("existing_result_investigation_applied"),
        "checklist_display_hints": payload.get("checklist_display_hints"),
        "workflow_checklist_title": payload.get("workflow_checklist_title"),
        "workflow_checklist_title_zh": payload.get("workflow_checklist_title_zh"),
        "workflow_checklist": _compact_workflow_checklist(payload.get("workflow_checklist")),
        "checklist_review_items": payload.get("checklist_review_items", []),
        "workflow_checklist_table": payload.get("workflow_checklist_table"),
        "workflow_checklist_table_zh": payload.get("workflow_checklist_table_zh"),
        "decision_boundary_table": payload.get("decision_boundary_table"),
        "decision_boundary_table_zh": payload.get("decision_boundary_table_zh"),
        "roadmap": _compact_roadmap_payload(payload.get("roadmap")),
        "agent_rendering_hints": _compact_agent_rendering_hints(payload.get("agent_rendering_hints")),
    }
    return {key: value for key, value in compacted.items() if value not in (None, [], {})}

def _compact_map_payload_for_analyze_summary(pipeline_map: Any) -> Dict[str, Any]:
    if not isinstance(pipeline_map, dict):
        return {}
    keep_keys = [
        "success",
        "path",
        "path_kind",
        "current_stage",
        "current_label",
        "current_label_zh",
        "current_stage_confidence",
        "scan",
        "scan_warning",
        "scan_warning_zh",
        "input_review_reason", "input_review_reason_zh",
        "checklist_review_items", "workflow_checklist_authoritative_for_missing_items",
        "scan_note", "scan_note_zh", "auto_scan_retry_performed",
        "auto_investigate_existing_performed", "retry_exhausted", "inferred_stages",
        "scan_retry_recommended",
        "default_user_facing_checklist",
        "default_user_facing_checklist_field",
        "default_user_facing_checklist_language",
        "default_user_facing_checklist_zh",
        "default_user_facing_checklist_field_zh",
        "workflow_checklist_title",
        "workflow_checklist_title_zh",
        "workflow_checklist_table",
        "workflow_checklist_table_zh",
        "decision_boundary_table",
        "decision_boundary_table_zh",
        "workflow_checklist",
        "recommended_action",
        "scenario",
        "deconvolution_methods",
        "agent_fallback",
        "agent_rendering_hints",
    ]
    compacted = {key: pipeline_map.get(key) for key in keep_keys}
    return {key: value for key, value in compacted.items() if value not in (None, [], {})}

def _slim_next_step_card_for_transport(card: Any) -> Dict[str, Any]:
    if not isinstance(card, dict):
        return {}
    compacted = {
        "id": card.get("id"),
        "kind": card.get("kind"),
        "priority": card.get("priority"),
        "title": card.get("title"),
        "command": card.get("command"),
        "why_this_is_recommended": _trim_text(card.get("why_this_is_recommended"), limit=160),
        "expected_result": _trim_text(card.get("expected_result"), limit=140),
        "existing_input_candidates": _compact_existing_input_candidates_for_transport(
            card.get("existing_input_candidates"),
            limit=2,
        ),
        "concise_confirmation_prompts": _compact_concise_confirmation_prompts_for_transport(
            card.get("concise_confirmation_prompts"),
            limit=1,
        ),
    }
    return {key: value for key, value in compacted.items() if value not in (None, [], {})}

def _compact_analyze_guidance_for_default_transport(guidance: Any, pipeline_map: Dict[str, Any]) -> Dict[str, Any]:
    if not isinstance(guidance, dict):
        guidance = {}
    ranked = [
        card
        for card in (
            _slim_next_step_card_for_transport(item)
            for item in _limited_sequence(guidance.get("ranked_next_step_options"), limit=4)
        )
        if card
    ]
    concise_confirmation_plan = _compact_concise_confirmation_plan_for_transport(
        guidance.get("concise_confirmation_plan", {})
        if isinstance(guidance.get("concise_confirmation_plan"), dict)
        else {}
    )
    response_guidance = guidance.get("response_guidance", {})
    if not isinstance(response_guidance, dict):
        response_guidance = {}
    compacted = {
        "current_stage": guidance.get("current_stage") or pipeline_map.get("current_stage"),
        "current_label": guidance.get("current_label") or pipeline_map.get("current_label"),
        "current_label_zh": pipeline_map.get("current_label_zh"),
        "current_stage_confidence": guidance.get("current_stage_confidence")
        or pipeline_map.get("current_stage_confidence"),
        "recommended_action": None if guidance.get("requires_clarification") else guidance.get("recommended_action") or pipeline_map.get("recommended_action"),
        "resume_recommended": guidance.get("resume_recommended"),
        "rerun_recommended": guidance.get("rerun_recommended"),
        "recommended_command": guidance.get("recommended_command"),
        "requires_clarification": guidance.get("requires_clarification", False),
        "recommendation_reason": guidance.get("recommendation_reason"),
        "missing_parameters": _limited_sequence(guidance.get("missing_parameters"), limit=4),
        "confirm_parameters": _compact_parameter_cards_for_transport(guidance.get("confirm_parameters"), limit=2),
        "important_optional_parameters": _compact_parameter_cards_for_transport(
            guidance.get("important_optional_parameters"),
            limit=2,
        ),
        "ranked_next_step_options": ranked,
        "concise_confirmation_plan": concise_confirmation_plan,
        "response_guidance": {
            "render_from_default_user_facing_checklist_first": True,
            "require_confirmation_before_upstream_recovery_or_overwrite": True,
            "render_decision_boundary_table_immediately_after_checklist": True,
            "do_not_read_tool_result_files": True,
            "do_not_shell_parse_mcp_json": True,
            "do_not_call_analyze_path_task_again_for_checklist_rendering": True,
            "prefer_concise_natural_language_confirmation_questions": response_guidance.get(
                "prefer_concise_natural_language_confirmation_questions",
                True,
            ),
            "ask_only_the_highest_impact_one_or_two_confirmation_items_first": response_guidance.get(
                "ask_only_the_highest_impact_one_or_two_confirmation_items_first",
                True,
            ),
        },
    }
    return {key: value for key, value in compacted.items() if value not in (None, [], {})}

def _compact_analyze_path_task_payload_for_default_transport(payload: Dict[str, Any]) -> Dict[str, Any]:
    pipeline_map = payload.get("pipeline_map", {})
    compact_pipeline_map = _compact_map_payload_for_analyze_summary(pipeline_map)
    guidance = _compact_analyze_guidance_for_default_transport(payload.get("agent_guidance"), compact_pipeline_map)
    compacted = {
        "success": payload.get("success"),
        "entrypoint": payload.get("entrypoint"),
        "path": payload.get("path"),
        "task": payload.get("task"),
        "current_stage": compact_pipeline_map.get("current_stage"),
        "current_label": compact_pipeline_map.get("current_label"),
        "current_label_zh": compact_pipeline_map.get("current_label_zh"),
        "current_stage_confidence": compact_pipeline_map.get("current_stage_confidence"),
        "default_user_facing_checklist": compact_pipeline_map.get("default_user_facing_checklist"),
        "default_user_facing_checklist_field": compact_pipeline_map.get("default_user_facing_checklist_field"),
        "default_user_facing_checklist_language": compact_pipeline_map.get("default_user_facing_checklist_language"),
        "pipeline_map": compact_pipeline_map,
        "recommendation": payload.get("recommendation"),
        "agent_guidance": guidance,
        "next_steps": [
            "Render default_user_facing_checklist directly; it is already localized when a localized checklist is available.",
            "After the checklist, leave a blank line and show pipeline_map.decision_boundary_table before any summary or options.",
            "Do not run python3 -c, jq, or similar parsers just to extract fields from this payload.",
            "Do not call analyze_path_task again just to render the checklist; use map_path or this compact payload.",
        ],
        "transport_compaction": {
            **(
                payload.get("transport_compaction")
                if isinstance(payload.get("transport_compaction"), dict)
                else {}
            ),
            "applied": True,
            "default_analyze_payload": "compact_summary",
            "rich_guidance_omitted_by_default": True,
            "prevents_tool_result_file_roundtrip": True,
        },
    }
    return {key: value for key, value in compacted.items() if value not in (None, [], {})}

def _summarize_map_payload_for_recommendation(payload: Optional[Dict[str, Any]]) -> Optional[Dict[str, Any]]:
    if not isinstance(payload, dict):
        return None

    scenario = payload.get("scenario", {})
    scenario_id = scenario.get("id") if isinstance(scenario, dict) else None
    summary: Dict[str, Any] = {
        "current_stage": payload.get("current_stage"),
        "current_label": payload.get("current_label"),
        "current_label_zh": payload.get("current_label_zh"),
        "current_stage_confidence": payload.get("current_stage_confidence"),
        "resume_recommended": payload.get("resume_recommended"),
        "rerun_recommended": payload.get("rerun_recommended"),
        "scan_warning": payload.get("scan_warning"),
        "completed_stage_labels": _limited_sequence(payload.get("completed_stage_labels"), limit=12),
        "completed_stage_labels_zh": _limited_sequence(payload.get("completed_stage_labels_zh"), limit=12),
        "next_stage_labels": _limited_sequence(payload.get("next_stage_labels"), limit=8),
        "next_stage_labels_zh": _limited_sequence(payload.get("next_stage_labels_zh"), limit=8),
    }
    if scenario_id:
        summary["scenario"] = {
            "id": scenario_id,
            "summary": scenario.get("summary"),
            "summary_zh": scenario.get("summary_zh"),
        }
    return {key: value for key, value in summary.items() if value not in (None, [], {})}
