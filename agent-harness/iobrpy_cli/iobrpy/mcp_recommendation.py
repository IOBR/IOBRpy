"""Directory recognition and ranked workflow guidance.

Runtime hooks stay on the original module to preserve its public integration API.
"""

from __future__ import annotations

from typing import Any, Dict, List, Optional, Sequence, Tuple

from . import mcp_server as _host


def _append_command_guidance(
    bucket: List[Dict[str, Any]],
    seen: set[str],
    command_name: Optional[str],
    *,
    map_payload: Optional[Dict[str, Any]] = None,
    reason: str,
    category: str,
    priority: int,
    mention_only_if_needed: bool = False,
    relevance_trigger: Optional[str] = None,
) -> None:
    if not command_name or command_name in seen:
        return
    try:
        card = _host._command_guidance_card(
            command_name,
            map_payload=map_payload,
            reason=reason,
            category=category,
            priority=priority,
            mention_only_if_needed=mention_only_if_needed,
            relevance_trigger=relevance_trigger,
        )
    except KeyError:
        return
    bucket.append(card)
    seen.add(command_name)

def _append_enriched_command_guidance(
    bucket: List[Dict[str, Any]],
    seen: set[str],
    command_name: Optional[str],
    *,
    map_payload: Optional[Dict[str, Any]] = None,
    reason: str,
    category: str,
    priority: int,
    extras: Optional[Dict[str, Any]] = None,
    mention_only_if_needed: bool = False,
    relevance_trigger: Optional[str] = None,
) -> None:
    if not command_name or command_name in seen:
        return
    try:
        card = _host._command_guidance_card(
            command_name,
            map_payload=map_payload,
            reason=reason,
            category=category,
            priority=priority,
            mention_only_if_needed=mention_only_if_needed,
            relevance_trigger=relevance_trigger,
        )
    except KeyError:
        return
    if extras:
        card.update(extras)
    bucket.append(card)
    seen.add(command_name)

def _sorted_guidance_cards(cards: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    return sorted(cards, key=lambda item: (int(item.get("priority", 999)), str(item.get("command", ""))))

def _task_text_tokens(text: str) -> str:
    return (text or "").strip().lower()

def _task_mentions_any(text: str, keywords: Sequence[str]) -> bool:
    haystack = _task_text_tokens(text)
    return any(keyword.lower() in haystack for keyword in keywords)

def _has_matrix_context(map_payload: Dict[str, Any], recommendation: Dict[str, Any]) -> bool:
    completed = set(map_payload.get("completed_stages", []))
    current_stage = map_payload.get("current_stage")
    recommended_command = recommendation.get("recommended_command")
    return (
        "tpm_matrix" in completed
        or current_stage in {"tpm_matrix", "signature_scoring", "deconvolution", "ligand_receptor", "clustering"}
        or recommended_command in {
            "tme_profile",
            "calculate_sig_score",
            "cibersort",
            "quantiseq",
            "epic",
            "mcpcounter",
            "estimate",
            "IPS",
            "LR_cal",
            "tme_cluster",
            "nmf",
            "bayesprism",
        }
    )

def _task_signal_matches(command_name: str, task_text: str) -> bool:
    spec = _host.TASK_COMMAND_SIGNAL_SPECS.get(command_name, {})
    return bool(spec) and _task_mentions_any(task_text, spec.get("keywords", []))

def _second_stage_reason_details(map_payload: Dict[str, Any], task: str) -> List[Dict[str, str]]:
    details: List[Dict[str, str]] = []
    seen: set[str] = set()

    def add(reason_id: str) -> None:
        if reason_id in seen:
            return
        summary = _host.SECOND_STAGE_REASON_SUMMARIES.get(reason_id)
        if not summary:
            return
        details.append({"id": reason_id, "summary": summary})
        seen.add(reason_id)

    current_stage_confidence = str(map_payload.get("current_stage_confidence") or "none")
    if current_stage_confidence in {"low", "none"}:
        add("low_current_stage_confidence")
    if map_payload.get("scan_warning"):
        add("scan_warning_present")
    if bool(map_payload.get("agent_fallback", {}).get("recommended")):
        add("agent_fallback_recommended")
    if map_payload.get("external_analysis_hints"):
        add("external_analysis_hints_present")
    if map_payload.get("likely_iobrpy_functions"):
        add("likely_iobrpy_results_detected")
    if map_payload.get("reusable_result_functions"):
        add("reusable_existing_results_detected")
    investigation = map_payload.get("existing_result_investigation", {})
    if isinstance(investigation, dict) and investigation.get("target_summaries"):
        add("existing_result_investigation_available")

    task_text = _task_text_tokens(task)
    if any(_task_signal_matches(command_name, task_text) for command_name in _host.TASK_COMMAND_SIGNAL_SPECS):
        add("task_mentions_specialized_or_nondefault_functions")

    return details

def _directory_evidence_samples(map_payload: Dict[str, Any]) -> List[Dict[str, Any]]:
    samples: List[Dict[str, Any]] = []
    detection_priority = {
        "confirmed_by_content": 0,
        "reusable_result": 1,
        "likely_iobrpy_result": 2,
    }
    detections = [
        item
        for item in map_payload.get("function_detections", [])
        if isinstance(item, dict)
        and item.get("status") in detection_priority
        and item.get("evidence")
    ]
    detections.sort(key=lambda item: (detection_priority.get(str(item.get("status")), 99), str(item.get("id", ""))))
    for item in detections[:4]:
        samples.append(
            {
                "kind": "function_detection",
                "id": item.get("id"),
                "label": item.get("label", item.get("id")),
                "recognition_status": item.get("status"),
                "status_label": item.get("status_label", item.get("status")),
                "paths": list(item.get("evidence", []))[:3],
                "note": item.get("note", ""),
            }
        )

    for hint in map_payload.get("external_analysis_hints", [])[:2]:
        if not isinstance(hint, dict):
            continue
        samples.append(
            {
                "kind": "external_analysis_hint",
                "id": hint.get("id"),
                "label": hint.get("label", hint.get("id")),
                "description": hint.get("description", ""),
                "paths": list(hint.get("evidence", []))[:3],
                "analysis_family_label": hint.get("analysis_family_label"),
                "confidence": hint.get("confidence"),
                "matched_signal_labels": list(hint.get("matched_signal_labels", []))[:4],
                "result_kind_labels": list(hint.get("result_kind_labels", []))[:3],
                "likely_tool_families": list(hint.get("likely_tool_families", []))[:3],
            }
        )

    investigation = map_payload.get("existing_result_investigation", {})
    if isinstance(investigation, dict):
        for summary in investigation.get("target_summaries", [])[:2]:
            if not isinstance(summary, dict) or not summary.get("finding_count"):
                continue
            samples.append(
                {
                    "kind": "existing_result_investigation",
                    "id": summary.get("id"),
                    "label": summary.get("label", summary.get("id")),
                    "finding_count": summary.get("finding_count", 0),
                    "bucket_counts": dict(summary.get("bucket_counts", {})),
                    "paths": list(summary.get("sample_paths", []))[:3],
                    "external_result_families": list(summary.get("external_result_families", []))[:3],
                    "external_result_kind_labels": list(summary.get("external_result_kind_labels", []))[:3],
                    "external_likely_tool_families": list(summary.get("external_likely_tool_families", []))[:3],
                }
            )

    return samples[:8]

def _external_result_interpretation_hints(map_payload: Dict[str, Any]) -> List[Dict[str, Any]]:
    hints: List[Dict[str, Any]] = []
    for item in map_payload.get("external_analysis_hints", [])[:4]:
        if not isinstance(item, dict):
            continue
        hints.append(
            {
                "source": "external_analysis_hint",
                "id": item.get("id"),
                "analysis_family_label": item.get("analysis_family_label", item.get("label", item.get("id"))),
                "confidence": item.get("confidence"),
                "family_summary": item.get("family_summary", item.get("description", "")),
                "matched_signal_labels": list(item.get("matched_signal_labels", []))[:5],
                "result_kind_labels": list(item.get("result_kind_labels", []))[:4],
                "likely_tool_families": list(item.get("likely_tool_families", []))[:4],
                "evidence_paths": list(item.get("evidence", []))[:3],
                "native_equivalence": item.get("native_equivalence", "external_family_only"),
                "reuse_guidance": (
                    "Treat this as external analysis-family evidence that may be reusable for interpretation, but do not claim the equivalent native iobrpy immune command already ran."
                ),
            }
        )

    investigation = map_payload.get("existing_result_investigation", {})
    if isinstance(investigation, dict):
        for summary in investigation.get("target_summaries", [])[:3]:
            if not isinstance(summary, dict):
                continue
            families = list(summary.get("external_result_families", []))
            if not families:
                continue
            hints.append(
                {
                    "source": "existing_result_investigation",
                    "id": summary.get("id"),
                    "analysis_family_label": ", ".join(families[:2]),
                    "confidence": "medium",
                    "family_summary": (
                        "Targeted existing-result investigation found external immune-side result families that deserve interpretation before deciding whether to reuse or rerun."
                    ),
                    "matched_signal_labels": list(summary.get("external_signal_labels", []))[:5],
                    "result_kind_labels": list(summary.get("external_result_kind_labels", []))[:4],
                    "likely_tool_families": list(summary.get("external_likely_tool_families", []))[:4],
                    "evidence_paths": list(summary.get("sample_paths", []))[:3],
                    "native_equivalence": "external_family_only",
                    "reuse_guidance": (
                        "Use these findings to explain what family of HLA/TCR result is already present, but keep native trust4/hla_typing provenance separate."
                    ),
                }
            )

    deduped: List[Dict[str, Any]] = []
    seen_keys: set[tuple[str, str]] = set()
    for item in hints:
        key = (str(item.get("source")), str(item.get("analysis_family_label")))
        if key in seen_keys:
            continue
        deduped.append(item)
        seen_keys.add(key)
    return deduped[:6]

def _candidate_function_hypotheses(
    map_payload: Dict[str, Any],
    recommendation: Dict[str, Any],
    task: str,
) -> List[Dict[str, Any]]:
    hypotheses: List[Dict[str, Any]] = []
    seen: set[str] = set()
    task_text = _task_text_tokens(task)
    detection_by_id = {
        str(item.get("id")): item
        for item in map_payload.get("function_detections", [])
        if isinstance(item, dict) and item.get("id")
    }
    status_priority = {
        "confirmed_by_content": 10,
        "reusable_result": 20,
        "likely_iobrpy_result": 30,
    }
    status_reason = {
        "confirmed_by_content": (
            "The scanned directory contains direct filename or content evidence for outputs associated with this command."
        ),
        "reusable_result": (
            "The directory appears to contain reusable results associated with this command, even if they were not promoted to fully confirmed native outputs."
        ),
        "likely_iobrpy_result": (
            "The directory looks like it may contain iobrpy-style results for this command, but the evidence is weaker and should be explained as a hypothesis."
        ),
    }

    detections = [
        item
        for item in detection_by_id.values()
        if item.get("status") in status_priority
    ]
    detections.sort(key=lambda item: (status_priority.get(str(item.get("status")), 99), str(item.get("id", ""))))
    for item in detections:
        _append_enriched_command_guidance(
            hypotheses,
            seen,
            str(item.get("id")),
            map_payload=map_payload,
            reason=status_reason[str(item.get("status"))],
            category="directory_recognition_hypothesis",
            priority=status_priority[str(item.get("status"))],
            extras={
                "recognition_source": "function_detection",
                "recognition_status": item.get("status"),
                "detection_note": item.get("note", ""),
                "evidence_paths": list(item.get("evidence", []))[:3],
            },
        )

    for idx, hint in enumerate(map_payload.get("external_analysis_hints", [])):
        if not isinstance(hint, dict):
            continue
        command_name = _host.EXTERNAL_HINT_COMMAND_MAP.get(str(hint.get("id")))
        if not command_name:
            continue
        _append_enriched_command_guidance(
            hypotheses,
            seen,
            command_name,
            map_payload=map_payload,
            reason=(
                "The directory naming or content suggests this analysis family may matter here, but it should be framed as an external or family-level hint rather than proof of native iobrpy execution."
            ),
            category="external_hint_hypothesis",
            priority=40 + idx,
            extras={
                "recognition_source": "external_analysis_hint",
                "hint_id": hint.get("id"),
                "hint_label": hint.get("label", hint.get("id")),
                "evidence_paths": list(hint.get("evidence", []))[:3],
                "analysis_family_label": hint.get("analysis_family_label"),
                "external_hint_confidence": hint.get("confidence"),
                "external_result_kind_labels": list(hint.get("result_kind_labels", []))[:3],
                "external_signal_labels": list(hint.get("matched_signal_labels", []))[:4],
                "likely_tool_families": list(hint.get("likely_tool_families", []))[:4],
                "family_summary": hint.get("family_summary"),
            },
        )

    for idx, (command_name, spec) in enumerate(_host.TASK_COMMAND_SIGNAL_SPECS.items()):
        if not _task_signal_matches(command_name, task_text):
            continue
        detection = detection_by_id.get(command_name, {})
        _append_enriched_command_guidance(
            hypotheses,
            seen,
            command_name,
            map_payload=map_payload,
            reason=str(spec.get("reason", "")),
            category="task_signal_hypothesis",
            priority=60 + idx,
            extras={
                "recognition_source": "task_signal",
                "task_signal_keywords": list(spec.get("keywords", [])),
                "evidence_paths": list(detection.get("evidence", []))[:3],
                "detection_note": detection.get("note", ""),
            },
            mention_only_if_needed=command_name in {"anno_eset", "mouse2human_eset", "log2_eset"} and not detection,
            relevance_trigger=(
                str(spec.get("question_why", ""))
                if command_name in {"anno_eset", "mouse2human_eset", "log2_eset"}
                else None
            ),
        )

    if _has_matrix_context(map_payload, recommendation):
        for offset, command_name in enumerate(["anno_eset", "mouse2human_eset", "log2_eset"]):
            if command_name in seen:
                continue
            spec = _host.TASK_COMMAND_SIGNAL_SPECS.get(command_name, {})
            _append_enriched_command_guidance(
                hypotheses,
                seen,
                command_name,
                map_payload=map_payload,
                reason=(
                    "This specialized matrix-preparation step is not part of the narrow default next-step list, but it becomes relevant when the user needs matrix cleanup before downstream analysis."
                ),
                category="latent_matrix_preparation_hypothesis",
                priority=120 + offset,
                extras={
                    "recognition_source": "matrix_context",
                    "evidence_paths": [],
                },
                mention_only_if_needed=True,
                relevance_trigger=str(spec.get("question_why", "")) or "Mention only if the matrix truly needs this preprocessing step.",
            )

    return _sorted_guidance_cards(hypotheses)

def _suggested_user_questions(
    map_payload: Dict[str, Any],
    recommendation: Dict[str, Any],
    task: str,
) -> List[Dict[str, str]]:
    questions: List[Dict[str, str]] = []
    seen: set[str] = set()

    def add(question_id: str, question: str, why_ask_now: str) -> None:
        if question_id in seen:
            return
        questions.append(
            {
                "id": question_id,
                "question": question,
                "why_ask_now": why_ask_now,
            }
        )
        seen.add(question_id)

    current_stage_confidence = str(map_payload.get("current_stage_confidence") or "none")
    if current_stage_confidence in {"low", "none"} or map_payload.get("scan_warning"):
        add(
            "confirm_expected_existing_outputs",
            "What outputs do you expect this directory to already contain, so I can check the ambiguous parts against your expectation?",
            "The deterministic scan still carries uncertainty, so expected outputs are the fastest way to disambiguate the directory state.",
        )

    if map_payload.get("external_analysis_hints"):
        hinted_labels = ", ".join(
            str(item.get("label", item.get("id")))
            for item in map_payload.get("external_analysis_hints", [])[:2]
            if isinstance(item, dict)
        )
        add(
            "confirm_external_reuse_or_rerun",
            f"Should the detected external-style results ({hinted_labels}) be reused as existing outputs, or do you want to rerun the equivalent native iobrpy step?",
            "External hints are informative, but they should not be silently treated as native iobrpy results.",
        )

    if map_payload.get("reusable_result_functions") or map_payload.get("likely_iobrpy_functions"):
        add(
            "resume_or_rerun_existing_results",
            "Do you want to continue from the detected intermediate results, or rerun from an earlier stage for a cleaner pipeline state?",
            "The directory appears to contain reusable or likely-iobrpy results, so resume-versus-rerun changes the best next command.",
        )

    task_text = _task_text_tokens(task)
    for command_name, spec in _host.TASK_COMMAND_SIGNAL_SPECS.items():
        if _task_signal_matches(command_name, task_text):
            add(
                str(spec.get("question_id", f"confirm_{command_name}")),
                str(spec.get("question", "")),
                str(spec.get("question_why", "")),
            )

    current_stage = str(map_payload.get("current_stage") or "")
    next_stages = set(map_payload.get("next_stages", []))
    if (
        "clustering" in next_stages
        or current_stage in {"deconvolution", "ligand_receptor", "clustering"}
        or _task_signal_matches("tme_cluster", task_text)
        or _task_signal_matches("nmf", task_text)
    ):
        clustering_candidates = _host._command_existing_input_candidates("tme_cluster", map_payload)
        for item in _host._command_pre_execution_questions("tme_cluster", clustering_candidates):
            add(
                str(item.get("id") or "confirm_clustering_matrix"),
                str(item.get("question") or ""),
                str(item.get("why_ask_now") or ""),
            )

    confirm_parameters = recommendation.get("confirm_parameters", [])
    if confirm_parameters:
        parameter_labels: List[str] = []
        for item in confirm_parameters:
            if isinstance(item, dict):
                label = (
                    item.get("display_name")
                    or item.get("parameter")
                    or item.get("name")
                    or item.get("id")
                )
            else:
                label = str(item)
            if label:
                parameter_labels.append(str(label))
        if parameter_labels:
            add(
                "confirm_recommendation_parameters",
                f"Before execution, can you confirm these high-impact parameters: {', '.join(parameter_labels[:3])}?",
                "These parameters materially change the chosen workflow or output interpretation.",
            )

    return questions

def _directory_recognition_payload(
    map_payload: Dict[str, Any],
    recommendation: Dict[str, Any],
    task: str,
) -> Dict[str, Any]:
    reason_details = _second_stage_reason_details(map_payload, task)
    evidence_samples = _directory_evidence_samples(map_payload)
    candidate_function_hypotheses = _candidate_function_hypotheses(map_payload, recommendation, task)
    suggested_user_questions = _suggested_user_questions(map_payload, recommendation, task)
    external_result_interpretation_hints = _external_result_interpretation_hints(map_payload)
    return {
        "layer_1_cli_scan": {
            "owner": "iobrpy-cli pipeline_map",
            "purpose": "Deterministically detect current stage, reusable outputs, and known workflow evidence.",
            "current_stage": map_payload.get("current_stage"),
            "current_label": map_payload.get("current_label"),
            "current_stage_confidence": map_payload.get("current_stage_confidence"),
            "scan_warning_present": bool(map_payload.get("scan_warning")),
            "agent_fallback_recommended": bool(map_payload.get("agent_fallback", {}).get("recommended")),
            "existing_result_investigation_available": bool(
                isinstance(map_payload.get("existing_result_investigation"), dict)
                and map_payload.get("existing_result_investigation", {}).get("target_summaries")
            ),
        },
        "layer_2_llm_reasoning_surface": {
            "enabled": True,
            "purpose": (
                "Use the host LLM to resolve directory ambiguity, explain uncertainty, and widen candidate-function judgment without replacing the deterministic pipeline_map scan."
            ),
            "should_expand_reasoning": bool(reason_details or candidate_function_hypotheses or suggested_user_questions),
            "reason_details": reason_details,
            "evidence_samples": evidence_samples,
            "candidate_function_hypotheses": candidate_function_hypotheses,
            "external_result_interpretation_hints": external_result_interpretation_hints,
            "suggested_user_questions": suggested_user_questions,
            "response_guidance": {
                "treat_pipeline_map_as_ground_truth_for_confirmed_results": True,
                "use_candidate_function_hypotheses_for_ambiguous_or_nondefault_capabilities": True,
                "use_external_result_interpretation_hints_for_hla_and_tcr_bcr_families": True,
                "explain_uncertainty_when_using_hypotheses": True,
                "do_not_claim_external_hints_are_native_iobrpy_results": True,
                "do_not_limit_function_judgment_to_the_current_stage_table": True,
            },
        },
    }

def _decision_paths_from_map_payload(map_payload: Dict[str, Any]) -> List[Dict[str, Any]]:
    scenario = map_payload.get("scenario", {}) if isinstance(map_payload.get("scenario", {}), dict) else {}
    recommended_choice = scenario.get("recommended_choice")
    details = scenario.get("choice_details", []) if isinstance(scenario.get("choice_details", []), list) else []
    paths: List[Dict[str, Any]] = []
    for item in details:
        if not isinstance(item, dict):
            continue
        command_cards: List[Dict[str, Any]] = []
        local_seen: set[str] = set()
        for idx, invocation in enumerate(item.get("suggested_commands", []) or []):
            command_name = _host._extract_command_name_from_invocation(invocation)
            _append_command_guidance(
                command_cards,
                local_seen,
                command_name,
                map_payload=map_payload,
                reason=f"This command is attached to the `{item.get('label', item.get('id', 'decision'))}` decision path.",
                category="decision_path",
                priority=idx,
            )
        paths.append(
            {
                "id": item.get("id"),
                "label": item.get("label"),
                "why_this_path_exists": item.get("when_to_choose", ""),
                "recommended_for_current_state": item.get("id") == recommended_choice,
                "commands": _sorted_guidance_cards(command_cards),
            }
        )
    return paths

def _recommended_and_alternative_commands(
    map_payload: Dict[str, Any],
    recommendation: Dict[str, Any],
    task: str,
) -> Dict[str, List[Dict[str, Any]]]:
    if recommendation.get("requires_clarification"):
        return {"recommended": [], "alternatives": [], "latent": []}
    recommended: List[Dict[str, Any]] = []
    alternatives: List[Dict[str, Any]] = []
    latent: List[Dict[str, Any]] = []
    seen: set[str] = set()

    checklist_index = _host._workflow_checklist_index(map_payload)
    next_stages = set(map_payload.get("next_stages", []))
    current_stage = str(map_payload.get("current_stage") or "")
    completed_stages = set(map_payload.get("completed_stages", []))
    deconv_payload = map_payload.get("deconvolution_methods", {})
    if isinstance(deconv_payload, dict):
        deconv_methods = {
            str(item)
            for item in (
                list(deconv_payload.get("detected_ids", []) or [])
                + list(deconv_payload.get("optional_detected_ids", []) or [])
            )
            if item
        }
        optional_missing_deconv_methods = {
            str(item) for item in (deconv_payload.get("optional_missing_ids", []) or []) if item
        }
    else:
        deconv_methods = {
            str(item.get("id"))
            for item in deconv_payload
            if isinstance(item, dict) and item.get("id")
        }
        optional_missing_deconv_methods = set()
    deconvolution_item = checklist_index.get("immune_deconvolution", {})
    star_merge_item = checklist_index.get("star_quant_merge", {})
    task_text = _task_text_tokens(task)
    recommended_command = recommendation.get("recommended_command")
    demote_broad_bundle_recommendation = (
        isinstance(recommended_command, str)
        and recommended_command in {"tme_profile", "runall"}
        and (
            current_stage in {"deconvolution", "ligand_receptor", "clustering"}
            or {"deconvolution", "ligand_receptor"}.issubset(completed_stages)
        )
    )

    if isinstance(recommended_command, str) and recommended_command:
        if demote_broad_bundle_recommendation:
            _append_command_guidance(
                alternatives,
                seen,
                recommended_command,
                map_payload=map_payload,
                reason=(
                    "This broad bundled workflow still matches the input type, but the directory already appears to be far downstream, so it is better treated as an optional rerun path rather than the default next step."
                ),
                category="broad_rerun_bundle",
                priority=45,
            )
        else:
            _append_command_guidance(
                recommended,
                seen,
                recommended_command,
                map_payload=map_payload,
                reason=recommendation.get("why", "This is the most likely workflow entrypoint for the detected input."),
                category="primary_recommendation",
                priority=10,
            )

    if recommended_command == "suppa":
        return {"recommended": recommended, "alternatives": [], "latent": []}

    suggested_invocations = []
    for key in ("suggested_commands",):
        suggested_invocations.extend(map_payload.get(key, []) or [])
    recommended_action = map_payload.get("recommended_action", {})
    if isinstance(recommended_action, dict):
        suggested_invocations.extend(recommended_action.get("suggested_commands", []) or [])
    scenario = map_payload.get("scenario", {})
    if isinstance(scenario, dict):
        for choice in scenario.get("choice_details", []) or []:
            if isinstance(choice, dict) and choice.get("id") == scenario.get("recommended_choice"):
                suggested_invocations.extend(choice.get("suggested_commands", []) or [])
                break

    priority_seed = 20
    for invocation in suggested_invocations:
        command_name = _host._extract_command_name_from_invocation(invocation)
        _append_command_guidance(
            recommended,
            seen,
            command_name,
            map_payload=map_payload,
            reason="This command is directly tied to the current roadmap position and next detected step.",
            category="next_step",
            priority=priority_seed,
        )
        priority_seed += 1

    if "clustering" in next_stages or current_stage == "ligand_receptor":
        _append_command_guidance(
            recommended,
            seen,
            "tme_cluster",
            map_payload=map_payload,
            reason="Clustering is the most direct missing downstream step after the currently detected TME and ligand-receptor results.",
            category="next_step",
            priority=30,
        )
        _append_command_guidance(
            alternatives,
            seen,
            "nmf",
            map_payload=map_payload,
            reason="NMF is a good alternative when you want latent programs or decomposition-based subtypes instead of only a direct clustering run.",
            category="alternative_analysis",
            priority=40,
        )

    if "ligand_receptor" in next_stages or current_stage == "deconvolution":
        _append_command_guidance(
            recommended,
            seen,
            "LR_cal",
            map_payload=map_payload,
            reason="Ligand-receptor analysis is the next standard downstream step after deconvolution or TPM-stage analysis.",
            category="next_step",
            priority=31,
        )

    if "signature_scoring" in next_stages:
        _append_command_guidance(
            recommended,
            seen,
            "calculate_sig_score",
            map_payload=map_payload,
            reason="Signature scoring is one of the next missing downstream steps on the detected roadmap.",
            category="next_step",
            priority=32,
        )

    if "deconvolution" in next_stages or current_stage in {"tpm_matrix", "signature_scoring"}:
        for idx, command_name in enumerate(["cibersort", "quantiseq", "epic", "mcpcounter", "estimate", "IPS"]):
            _append_command_guidance(
                alternatives,
                seen,
                command_name,
                map_payload=map_payload,
                reason="This is a valid standalone downstream TME method if the user wants a narrower analysis instead of the full bundled workflow.",
                category="standalone_downstream_method",
                priority=60 + idx,
            )
        if "bayesprism" not in deconv_methods:
            _append_command_guidance(
                alternatives,
                seen,
                "bayesprism",
                map_payload=map_payload,
                reason="BayesPrism is not part of the default bundled TME methods, but it is relevant if the user wants an additional Bayesian deconvolution branch and it can use IOBRpy's bundled reference by default.",
                category="optional_downstream_method",
                priority=70,
            )

    if (
        isinstance(deconvolution_item, dict)
        and str(deconvolution_item.get("status")) == "partial"
        and "bayesprism" in optional_missing_deconv_methods
    ):
        _append_command_guidance(
            alternatives,
            seen,
            "bayesprism",
            map_payload=map_payload,
            reason="The default TME bundle is partially complete. BayesPrism is not part of that bundle, but it is still available as an optional standalone Bayesian branch requiring bulk counts compatible with the selected reference.",
            category="missing_optional_downstream_method",
            priority=42,
        )

    if isinstance(star_merge_item, dict) and str(star_merge_item.get("status")) == "partial":
        _append_command_guidance(
            alternatives,
            seen,
            "merge_star_count",
            map_payload=map_payload,
            reason="STAR-side outputs are already present but the merged count matrix still looks incomplete, so merge_star_count is a concrete backfill option rather than a vague upstream rerun.",
            category="backfill_upstream_gap",
            priority=43,
        )

    if _task_mentions_any(task_text, ["tcr", "bcr", "vdj", "repertoire", "clonotype"]) or any(
        hint.get("id") == "external_tcr_bcr"
        for hint in map_payload.get("external_analysis_hints", [])
        if isinstance(hint, dict)
    ):
        _append_command_guidance(
            alternatives,
            seen,
            "trust4",
            map_payload=map_payload,
            reason="The task or detected directory hints suggest TCR/BCR repertoire analysis may be relevant.",
            category="immune_branch",
            priority=80,
        )

    if _task_mentions_any(task_text, ["hla", "typing", "spechla"]) or any(
        hint.get("id") == "external_hla"
        for hint in map_payload.get("external_analysis_hints", [])
        if isinstance(hint, dict)
    ):
        _append_command_guidance(
            alternatives,
            seen,
            "hla_typing",
            map_payload=map_payload,
            reason="The task or detected directory hints suggest HLA typing may be relevant.",
            category="immune_branch",
            priority=81,
        )

    if _has_matrix_context(map_payload, recommendation):
        _append_command_guidance(
            latent,
            seen,
            "anno_eset",
            map_payload=map_payload,
            reason="This becomes relevant when the matrix needs identifier annotation or duplicate-probe collapsing before downstream scoring or deconvolution.",
            category="specialized_matrix_preparation",
            priority=100,
            mention_only_if_needed=True,
            relevance_trigger="Mention when the user needs annotation, probe-to-symbol mapping, or duplicate collapsing.",
        )
        _append_command_guidance(
            latent,
            seen,
            "mouse2human_eset",
            map_payload=map_payload,
            reason="This becomes relevant when the matrix uses mouse symbols but downstream workflows need human symbols.",
            category="specialized_matrix_preparation",
            priority=101,
            mention_only_if_needed=True,
            relevance_trigger="Mention when the user asks for mouse-to-human symbol conversion or cross-species preprocessing.",
        )
        _append_command_guidance(
            latent,
            seen,
            "log2_eset",
            map_payload=map_payload,
            reason="This becomes relevant when the user explicitly needs log2(x+1) transformed values before a downstream step or visualization.",
            category="specialized_matrix_preparation",
            priority=102,
            mention_only_if_needed=True,
            relevance_trigger="Mention when the user explicitly asks for log transformation or a downstream step requires it.",
        )

    return {
        "recommended": _sorted_guidance_cards(recommended),
        "alternatives": _sorted_guidance_cards(alternatives),
        "latent": _sorted_guidance_cards(latent),
    }
