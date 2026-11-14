"""Current-state assessment and user-facing next steps.

Runtime hooks stay on the original module to preserve its public integration API.
"""

from __future__ import annotations

from typing import Any, Dict, List, Optional, Sequence, Tuple

from . import mcp_server as _host


def _workflow_checklist_index(map_payload: Dict[str, Any]) -> Dict[str, Dict[str, Any]]:
    return {
        str(item.get("id")): item
        for item in map_payload.get("workflow_checklist", [])
        if isinstance(item, dict) and item.get("id")
    }

def _user_visible_checklist_labels(map_payload: Dict[str, Any], statuses: Sequence[str], *, limit: int = 4) -> List[str]:
    labels: List[str] = []
    for item in map_payload.get("workflow_checklist", []):
        if not isinstance(item, dict):
            continue
        if str(item.get("status")) not in statuses:
            continue
        label = str(item.get("label") or item.get("label_zh") or item.get("id") or "").strip()
        if label and label not in labels:
            labels.append(label)
        if len(labels) >= limit:
            break
    return labels

def _checklist_path_examples(
    map_payload: Dict[str, Any],
    statuses: Sequence[str],
    *,
    limit_items: int = 3,
    limit_paths_per_item: int = 2,
) -> List[Dict[str, Any]]:
    examples: List[Dict[str, Any]] = []
    for item in map_payload.get("workflow_checklist", []):
        if not isinstance(item, dict):
            continue
        if str(item.get("status")) not in statuses:
            continue
        paths = _host._dedupe_text_values(
            item.get("evidence_display_paths", [])
            or item.get("evidence_paths", [])
            or item.get("raw_evidence_paths", []),
            limit=limit_paths_per_item,
        )
        if not paths:
            continue
        examples.append(
            {
                "id": str(item.get("id") or ""),
                "label": str(item.get("label") or item.get("label_zh") or item.get("id") or ""),
                "paths": paths,
            }
        )
        if len(examples) >= limit_items:
            break
    return examples

_STAGE_LABEL_OVERRIDES: Dict[str, str] = {
    "raw_fastq": "Raw FASTQ data",
    "fastq_qc": "Read QC and trimming",
    "salmon_quant": "Salmon quantification",
    "salmon_merge": "Salmon merge",
    "prepare_salmon": "TPM matrix preparation",
    "star_quant": "STAR quantification",
    "star_merge": "STAR count merge",
    "count2tpm": "TPM matrix generation",
    "tpm_matrix": "TPM matrix",
    "signature_scoring": "Signature scoring",
    "deconvolution": "Immune deconvolution",
    "ligand_receptor": "Ligand-receptor analysis",
    "clustering": "TME clustering or subtyping",
    "hla_typing": "HLA typing",
    "trust4": "TCR/BCR repertoire analysis",
}

def _user_visible_value_labels(
    values: Sequence[Any],
    *,
    limit: int = 4,
    treat_as_stage_ids: bool = False,
) -> List[str]:
    labels: List[str] = []
    for value in values:
        if isinstance(value, dict):
            text = (
                value.get("label")
                or value.get("label_zh")
                or value.get("title")
                or value.get("id")
                or value.get("command")
                or ""
            )
        else:
            text = value
        label = str(text or "").strip()
        if not label:
            continue
        if treat_as_stage_ids:
            label = _STAGE_LABEL_OVERRIDES.get(label, label.replace("_", " ").title())
        if label not in labels:
            labels.append(label)
        if len(labels) >= limit:
            break
    return labels

def _reason_card(
    *,
    reason_id: str,
    priority: int,
    category: str,
    detail: str,
    evidence_labels: Sequence[str] = (),
    effect_on_recommendation: str = "",
) -> Dict[str, Any]:
    return {
        "id": reason_id,
        "priority": priority,
        "category": category,
        "detail": detail,
        "evidence_labels": list(evidence_labels),
        "effect_on_recommendation": effect_on_recommendation,
    }

def _current_state_assessment(
    map_payload: Dict[str, Any],
    recommendation: Dict[str, Any],
    command_guidance: Dict[str, List[Dict[str, Any]]],
) -> Dict[str, Any]:
    scenario = map_payload.get("scenario", {}) if isinstance(map_payload.get("scenario", {}), dict) else {}
    scenario_id = str(scenario.get("id") or "")
    current_label = str(map_payload.get("current_label") or map_payload.get("current_stage") or "Unclassified")
    current_stage = str(map_payload.get("current_stage") or "")
    current_stage_confidence = str(map_payload.get("current_stage_confidence") or "none")
    completed_stages = set(map_payload.get("completed_stages", []))
    next_stages = set(map_payload.get("next_stages", []))
    if not scenario_id:
        if current_stage in {"deconvolution", "ligand_receptor", "clustering"} or {"deconvolution", "ligand_receptor"}.issubset(completed_stages):
            scenario_id = "downstream_partial" if next_stages else "downstream_complete"
        elif current_stage in {"tpm_matrix", "signature_scoring"} or "tpm_matrix" in completed_stages:
            scenario_id = "tpm_ready"
        elif current_stage in {"fastq_qc", "salmon_quant", "salmon_merge", "prepare_salmon", "star_quant", "star_merge", "count2tpm"}:
            scenario_id = "upstream_partial"
        elif "raw_fastq" in completed_stages:
            scenario_id = "raw_fastq_only"
    completed_labels = _user_visible_checklist_labels(map_payload, ["completed"], limit=5)
    partial_labels = _user_visible_checklist_labels(map_payload, ["partial"], limit=4)
    pending_labels = _user_visible_checklist_labels(map_payload, ["pending"], limit=4)
    external_labels = _user_visible_checklist_labels(map_payload, ["external"], limit=3)
    if not completed_labels:
        completed_labels = _user_visible_value_labels(map_payload.get("completed_stage_labels", []), limit=5)
    if not completed_labels and completed_stages:
        completed_labels = _user_visible_value_labels(
            list(completed_stages),
            limit=5,
            treat_as_stage_ids=True,
        )
    if not completed_labels:
        completed_labels = _user_visible_value_labels(
            map_payload.get("reusable_result_functions", []),
            limit=5,
            treat_as_stage_ids=True,
        )
    if not partial_labels:
        partial_labels = _user_visible_value_labels(map_payload.get("supplementary_stage_labels", []), limit=4)
    if not pending_labels:
        pending_labels = _user_visible_value_labels(map_payload.get("next_stage_labels", []), limit=4)
    if not pending_labels and next_stages:
        pending_labels = _user_visible_value_labels(
            list(next_stages),
            limit=4,
            treat_as_stage_ids=True,
        )
    if not external_labels:
        external_labels = _user_visible_value_labels(
            map_payload.get("external_analysis_hints", []),
            limit=3,
        )
    if not external_labels:
        investigation = map_payload.get("existing_result_investigation", {})
        if isinstance(investigation, dict):
            external_labels = _user_visible_value_labels(
                investigation.get("target_summaries", []),
                limit=3,
            )
    reusable_path_examples = _checklist_path_examples(map_payload, ["completed", "partial"], limit_items=4)
    summary_signals: List[Dict[str, Any]] = []
    profile_tags: List[str] = []

    if scenario_id in {"downstream_complete", "downstream_partial"}:
        overall_assessment = (
            "This path looks much more like an already-processed result directory than a fresh pipeline input. "
            "The main question is what to add or interpret next, not which broad workflow to start from scratch."
        )
        default_posture = "reuse_existing_results_before_any_rerun"
        default_posture_reason = (
            "Most of the expensive upstream and downstream work appears to be reusable, so broad reruns should be treated as optional rather than default."
        )
        default_posture_reason_ids = ["processed_results_dominate", "reuse_cheaper_than_restart"]
        profile_tags.extend(["processed_results", "downstream_context"])
    elif scenario_id == "tpm_ready":
        overall_assessment = (
            "This path looks ready for downstream matrix-based analysis, so the next step should usually be a focused downstream method rather than upstream quantification."
        )
        default_posture = "continue_from_matrix_stage"
        default_posture_reason = (
            "A TPM-like matrix already appears to exist, so the user can choose targeted downstream analyses directly."
        )
        default_posture_reason_ids = ["matrix_ready", "downstream_methods_preferred"]
        profile_tags.extend(["matrix_ready", "downstream_context"])
    elif scenario_id == "upstream_partial":
        overall_assessment = (
            "This path looks resumable from an intermediate upstream stage rather than empty, so continuing from the current stage is usually cheaper than restarting."
        )
        default_posture = "resume_current_pipeline_position"
        default_posture_reason = (
            "Reusable intermediate outputs appear to exist, so a full rerun would likely repeat work unnecessarily."
        )
        default_posture_reason_ids = ["intermediate_results_present", "resume_cheaper_than_restart"]
        profile_tags.extend(["resumable", "upstream_context"])
    elif scenario_id == "raw_fastq_only":
        overall_assessment = (
            "This path mainly looks like raw input data, so the default next step is to choose the right workflow entrypoint rather than interpret existing outputs."
        )
        default_posture = "choose_pipeline_entrypoint"
        default_posture_reason = (
            "There is not enough reusable processed output yet to justify a downstream-only plan."
        )
        default_posture_reason_ids = ["raw_input_only", "no_reusable_processed_outputs"]
        profile_tags.extend(["raw_input", "pipeline_entry_needed"])
    else:
        overall_assessment = (
            "The directory state is not cleanly classifiable, so the safest default is to explain uncertainty and narrow the task before executing anything broad."
        )
        default_posture = "resolve_ambiguity_first"
        default_posture_reason = (
            "The current stage or result provenance is still ambiguous enough that a one-shot workflow choice would be premature."
        )
        default_posture_reason_ids = ["directory_state_ambiguous"]
        profile_tags.append("ambiguous")

    if current_label:
        overall_assessment = f"{overall_assessment} The best deterministic roadmap position right now is `{current_label}`."

    reuse_highlights = completed_labels or _user_visible_value_labels(
        map_payload.get("completed_stage_labels", []),
        limit=5,
    )
    missing_or_optional_followups = pending_labels + partial_labels
    caution_highlights: List[str] = []
    if external_labels:
        caution_highlights.append(
            f"External-only result hints are present for: {', '.join(external_labels[:3])}."
        )
    if map_payload.get("scan_warning"):
        caution_highlights.append(str(map_payload.get("scan_warning")))
    elif map_payload.get("scan_note"):
        caution_highlights.append(str(map_payload.get("scan_note")))
    if current_stage_confidence in {"low", "none"}:
        caution_highlights.append(
            "Current-stage confidence is not strong, so suggestions should be framed with uncertainty."
        )

    next_step_bias = [
        item.get("command")
        for item in command_guidance.get("recommended", [])
        if isinstance(item, dict) and item.get("command")
    ][:4]

    if reuse_highlights:
        summary_signals.append(
            _reason_card(
                reason_id="reusable_outputs_detected",
                priority=10,
                category="positive",
                detail="Several stages already look reusable, so the answer should start from what exists rather than from a fresh workflow template.",
                evidence_labels=reuse_highlights[:4],
                effect_on_recommendation="prefer_reuse_or_fill_missing_branches",
            )
        )
    if partial_labels or pending_labels:
        summary_signals.append(
            _reason_card(
                reason_id="remaining_followup_gaps",
                priority=20,
                category="gap",
                detail="There are still unresolved or optional follow-up branches, so the next-step explanation should distinguish missing essentials from optional add-ons.",
                evidence_labels=(partial_labels + pending_labels)[:4],
                effect_on_recommendation="rank_gap_filling_above_broad_reruns",
            )
        )
    if external_labels:
        profile_tags.append("external_hints")
        summary_signals.append(
            _reason_card(
                reason_id="external_result_hints_present",
                priority=30,
                category="caution",
                detail="Some detected outputs look external rather than natively generated by iobrpy, so reuse and provenance should be discussed explicitly.",
                evidence_labels=external_labels[:3],
                effect_on_recommendation="ask_reuse_vs_rerun_for_external_results",
            )
        )
    if map_payload.get("scan_warning"):
        profile_tags.append("scan_uncertainty")
        summary_signals.append(
            _reason_card(
                reason_id="scan_warning_present",
                priority=40,
                category="caution",
                detail=str(map_payload.get("scan_warning")),
                effect_on_recommendation="keep_uncertainty_visible_in_the_summary",
            )
        )
    elif map_payload.get("scan_note"):
        summary_signals.append(
            _reason_card(
                reason_id="scan_strategy_note",
                priority=45,
                category="scan_note",
                detail=str(map_payload.get("scan_note")),
                effect_on_recommendation="explain_scan_scope_when_relevant",
            )
        )
    if current_stage_confidence in {"low", "none"}:
        profile_tags.append("low_confidence")
        summary_signals.append(
            _reason_card(
                reason_id="current_stage_confidence_low",
                priority=50,
                category="uncertainty",
                detail="Current-stage confidence is not strong, so the final summary should sound appropriately tentative rather than overly certain.",
                effect_on_recommendation="prefer_disambiguation_before_committing_to_one_workflow",
            )
        )
    if any(
        isinstance(item, dict) and item.get("category") == "broad_rerun_bundle"
        for item in command_guidance.get("alternatives", [])
    ):
        summary_signals.append(
            _reason_card(
                reason_id="broad_bundle_demoted",
                priority=60,
                category="ranking",
                detail="A broad bundled workflow still matches the input type, but it should be explained as an optional rerun path rather than the default next step.",
                effect_on_recommendation="keep_broad_reruns_below_targeted_followups",
            )
        )

    return {
        "directory_profile": scenario_id or "unknown",
        "profile_tags": profile_tags,
        "overall_assessment": overall_assessment,
        "fallback_one_line_assessment": overall_assessment,
        "default_posture": default_posture,
        "default_posture_reason": default_posture_reason,
        "default_posture_reason_ids": default_posture_reason_ids,
        "summary_signals": sorted(summary_signals, key=lambda item: (int(item.get("priority", 999)), str(item.get("id", "")))),
        "reuse_highlights": reuse_highlights,
        "reusable_path_examples": reusable_path_examples,
        "missing_or_optional_followups": missing_or_optional_followups,
        "caution_highlights": caution_highlights,
        "next_step_bias": next_step_bias,
        "recommended_conversation_order": [
            "show_workflow_checklist",
            "summarize_current_state_in_plain_language",
            "explain_why_reuse_or_resume_is_or_is_not_default",
            "present_ranked_next_step_cards",
        ],
        "do_not_default_to": [
            "broad bundled reruns when most downstream outputs already exist",
            "assuming external hints prove native iobrpy execution",
        ],
        "recommended_command_from_input_only": recommendation.get("recommended_command"),
        "llm_summary_contract": {
            "compose_summary_in_your_own_words": True,
            "prefer_summary_signals_over_fallback_one_line_assessment": True,
            "must_cover": [
                "what_state_the_directory_most_likely_represents",
                "what_can_be_reused",
                "what_is_still_missing_or_optional",
            ],
            "name_reusable_paths_when_helpful": True,
            "mention_when_present": [
                "external_result_hints",
                "scan_uncertainty",
                "low_stage_confidence",
            ],
            "avoid": [
                "reading the fallback assessment aloud verbatim",
                "jumping straight to a command before framing reuse_vs_rerun",
            ],
        },
    }

def _non_command_next_step_card(
    *,
    card_id: str,
    title: str,
    why: str,
    required_inputs: Sequence[str],
    expected_result: str,
    priority: int,
    posture: str,
    ranking_reasons: Optional[Sequence[Dict[str, Any]]] = None,
    tradeoffs: Optional[Sequence[str]] = None,
    when_not_to_choose: str = "",
    existing_input_candidates: Optional[Sequence[Dict[str, Any]]] = None,
    project_context_notes: Optional[Sequence[str]] = None,
) -> Dict[str, Any]:
    return {
        "id": card_id,
        "kind": "non_command",
        "priority": priority,
        "posture": posture,
        "title": title,
        "why_this_is_recommended": why,
        "ranking_reasons": list(ranking_reasons or []),
        "required_inputs": list(required_inputs),
        "expected_result": expected_result,
        "tradeoffs": list(tradeoffs or []),
        "when_not_to_choose": when_not_to_choose,
        "existing_input_candidates": list(existing_input_candidates or []),
        "project_context_notes": list(project_context_notes or []),
    }

def _command_next_step_card(
    card: Dict[str, Any],
    *,
    priority: int,
    posture: str,
    ranking_reasons: Optional[Sequence[Dict[str, Any]]] = None,
    tradeoffs: Optional[Sequence[str]] = None,
    when_not_to_choose: str = "",
) -> Dict[str, Any]:
    return {
        "id": f"command:{card.get('command')}",
        "kind": "command",
        "priority": priority,
        "posture": posture,
        "command": card.get("command"),
        "title": str(card.get("command") or ""),
        "why_this_is_recommended": card.get("why_recommended", ""),
        "ranking_reasons": list(ranking_reasons or []),
        "required_inputs": card.get("required_inputs", []),
        "input_expectations": card.get("input_expectations", []),
        "expected_result": ", ".join(card.get("expected_outputs", [])) if card.get("expected_outputs") else "",
        "confirm_parameters": card.get("confirm_parameters", []),
        "important_optional_parameters": card.get("important_optional_parameters", []),
        "existing_input_candidates": card.get("existing_input_candidates", []),
        "upstream_recovery_paths": card.get("upstream_recovery_paths", []),
        "detected_input_story": card.get("detected_input_story", ""),
        "agent_reasoning_rules": card.get("agent_reasoning_rules", []),
        "execution_guardrails": card.get("execution_guardrails", []),
        "pre_execution_questions": card.get("pre_execution_questions", []),
        "concise_confirmation_prompts": card.get("concise_confirmation_prompts", []),
        "project_context_notes": card.get("project_context_notes", []),
        "tradeoffs": list(tradeoffs or []),
        "when_not_to_choose": when_not_to_choose,
        "category": card.get("category"),
    }

def _concise_confirmation_plan(next_step_cards: Sequence[Dict[str, Any]]) -> Dict[str, Any]:
    items: List[Dict[str, Any]] = []
    seen_prompt_ids: set[str] = set()
    for card in next_step_cards:
        if not isinstance(card, dict):
            continue
        for prompt in card.get("concise_confirmation_prompts", []):
            if not isinstance(prompt, dict):
                continue
            prompt_id = str(prompt.get("id") or "")
            if not prompt_id or prompt_id in seen_prompt_ids:
                continue
            items.append(
                {
                    **prompt,
                    "for_card_id": card.get("id"),
                    "for_command": card.get("command"),
                    "priority": card.get("priority"),
                }
            )
            seen_prompt_ids.add(prompt_id)
            if len(items) >= 4:
                break
        if len(items) >= 4:
            break

    return {
        "prefer_brief_numbered_questions": True,
        "ask_at_most_this_many_items_first": 2,
        "opening": "Before execution, ask only the one or two highest-impact confirmation questions first.",
        "opening_zh": "继续执行前，只先确认最关键的 1 到 2 件事。",
        "items": items,
    }

def _user_facing_next_step_cards(
    map_payload: Dict[str, Any],
    recommendation: Dict[str, Any],
    command_guidance: Dict[str, List[Dict[str, Any]]],
) -> List[Dict[str, Any]]:
    scenario = map_payload.get("scenario", {}) if isinstance(map_payload.get("scenario", {}), dict) else {}
    scenario_id = str(scenario.get("id") or "")
    current_stage = str(map_payload.get("current_stage") or "")
    completed_stages = set(map_payload.get("completed_stages", []))
    next_stages = set(map_payload.get("next_stages", []))
    if not scenario_id:
        if current_stage in {"deconvolution", "ligand_receptor", "clustering"} or {"deconvolution", "ligand_receptor"}.issubset(completed_stages):
            scenario_id = "downstream_partial" if next_stages else "downstream_complete"
        elif current_stage in {"tpm_matrix", "signature_scoring"} or "tpm_matrix" in completed_stages:
            scenario_id = "tpm_ready"
    checklist_index = _workflow_checklist_index(map_payload)
    tme_profile_input_candidates = _host._command_existing_input_candidates("tme_profile", map_payload)
    bayesprism_input_candidates = _host._command_existing_input_candidates("bayesprism", map_payload)
    bayesprism_context_notes = list(_host._command_profile("bayesprism").get("project_context_notes", []))
    cards: List[Dict[str, Any]] = []
    seen_ids: set[str] = set()

    def add_card(card: Dict[str, Any]) -> None:
        card_id = str(card.get("id") or "")
        if not card_id or card_id in seen_ids:
            return
        cards.append(card)
        seen_ids.add(card_id)

    if scenario_id in {"downstream_complete", "downstream_partial"}:
        add_card(
            _non_command_next_step_card(
                card_id="inspect_or_summarize_existing_results",
                title="Inspect or summarize the existing results before rerunning anything broad",
                why=(
                    "This directory already looks heavily processed, so the first high-value step is to decide whether you want interpretation, one missing downstream branch, or a true rerun."
                ),
                required_inputs=[
                    "The existing result directories already detected under the path",
                ],
                expected_result=(
                    "A clear decision about whether to add one focused downstream analysis, reuse external results, or rerun a broader workflow."
                ),
                priority=5,
                posture="recommended",
                ranking_reasons=[
                    _reason_card(
                        reason_id="processed_directory_first_decision",
                        priority=5,
                        category="ranking",
                        detail="The path already looks heavily processed, so the first recommendation should frame the decision before it jumps into commands.",
                        effect_on_recommendation="explain_decision_frame_before_listing_actions",
                    )
                ],
                tradeoffs=[
                    "This does not run a new analysis by itself; it improves the choice of the next real action.",
                ],
                existing_input_candidates=bayesprism_input_candidates[:2],
            )
        )

    priority_seed = 10
    for card in command_guidance.get("recommended", []):
        if not isinstance(card, dict):
            continue
        add_card(
            _command_next_step_card(
                card,
                priority=priority_seed,
                posture="recommended",
                ranking_reasons=[
                    _reason_card(
                        reason_id=f"rank_{card.get('command')}",
                        priority=priority_seed,
                        category="ranking",
                        detail=str(card.get("why_recommended", "")),
                        effect_on_recommendation="keep_this_above_optional_or_broader_paths",
                    )
                ],
            )
        )
        priority_seed += 5

    for card in command_guidance.get("alternatives", []):
        if not isinstance(card, dict):
            continue
        if str(card.get("category")) == "broad_rerun_bundle":
            add_card(
                _command_next_step_card(
                    card,
                    priority=priority_seed,
                    posture="conditional",
                    ranking_reasons=[
                        _reason_card(
                            reason_id=f"rank_{card.get('command')}_conditional",
                            priority=priority_seed,
                            category="ranking",
                            detail="This is still relevant, but it should be explained as a larger rerun path rather than the default next move.",
                            effect_on_recommendation="keep_below_targeted_gap_filling_steps",
                        )
                    ],
                    tradeoffs=[
                        "This usually repeats more work and compute than a focused downstream follow-up.",
                    ],
                    when_not_to_choose="Skip this when you only need to fill one missing downstream branch instead of regenerating a broad bundled workflow.",
                )
            )
        else:
            add_card(
                _command_next_step_card(
                    card,
                    priority=priority_seed,
                    posture="optional",
                    ranking_reasons=[
                        _reason_card(
                            reason_id=f"rank_{card.get('command')}_optional",
                            priority=priority_seed,
                            category="ranking",
                            detail=str(card.get("why_recommended", "")),
                            effect_on_recommendation="present_as_optional_breadth_or_specialization",
                        )
                    ],
                )
            )
        priority_seed += 5

    immune_item = checklist_index.get("immune_deconvolution", {})
    if isinstance(immune_item, dict) and str(immune_item.get("status")) == "partial":
        add_card(
            _non_command_next_step_card(
                card_id="consider_missing_deconvolution_methods",
                title="Decide whether to fill the missing default TME methods",
                why=(
                    "The directory already contains some deconvolution outputs, so the next decision is whether to keep the current usable result set or add the remaining default tme_profile/runall methods."
                ),
                required_inputs=[
                    "The detected TPM-like matrix that can feed the missing default TME methods",
                ],
                expected_result=(
                    "A deliberate choice between keeping the current deconvolution set as-is or adding concrete default methods such as EPIC, quanTIseq, MCPcounter, ESTIMATE, or IPS. BayesPrism should be presented separately as an optional standalone branch, not as part of tme_profile."
                ),
                priority=35,
                posture="optional",
                ranking_reasons=[
                    _reason_card(
                        reason_id="missing_default_deconvolution_methods",
                        priority=35,
                        category="gap",
                        detail="The current directory is usable already, so default-method backfilling should be described as a targeted completeness decision rather than a mandatory rerun.",
                        effect_on_recommendation="treat_as_targeted_default_method_backfill",
                    )
                ],
                existing_input_candidates=tme_profile_input_candidates or bayesprism_input_candidates,
                project_context_notes=[
                    "The default downstream bundle has six methods: CIBERSORT, IPS, ESTIMATE, MCPcounter, quanTIseq, and EPIC.",
                    "BayesPrism is standalone and should not be counted as missing from tme_profile or runall.",
                    *bayesprism_context_notes,
                ],
            )
        )

    if map_payload.get("external_analysis_hints"):
        add_card(
            _non_command_next_step_card(
                card_id="decide_external_reuse_vs_native_rerun",
                title="Decide whether external immune-side results should be reused or rerun natively",
                why=(
                    "The path contains external-analysis hints, so the next decision is whether those outputs are good enough to reuse or whether you want native iobrpy provenance."
                ),
                required_inputs=[
                    "The existing external result files and the user goal for reproducibility",
                ],
                expected_result=(
                    "A clear choice between reusing external outputs and rerunning the native counterpart such as trust4 or hla_typing."
                ),
                priority=40,
                posture="conditional",
                ranking_reasons=[
                    _reason_card(
                        reason_id="external_results_need_provenance_decision",
                        priority=40,
                        category="provenance",
                        detail="External results change how strongly the agent can claim provenance and reproducibility.",
                        effect_on_recommendation="make_reuse_vs_native_rerun_explicit",
                    )
                ],
            )
        )

    rerun_choices = {
        str(item.get("id")): item
        for item in scenario.get("choice_details", [])
        if isinstance(item, dict)
    }
    if "rerun_current_stage" in rerun_choices:
        add_card(
            _non_command_next_step_card(
                card_id="rerun_current_stage_only_if_needed",
                title="Rerun only the current stage if the existing outputs are wrong or incomplete",
                why=str(rerun_choices["rerun_current_stage"].get("when_to_choose", "")),
                required_inputs=[
                    "The same inputs required by the current stage",
                ],
                expected_result="A regenerated version of the current stage without repeating the entire workflow.",
                priority=80,
                posture="conditional",
                ranking_reasons=[
                    _reason_card(
                        reason_id="rerun_current_stage_is_fallback",
                        priority=80,
                        category="rerun",
                        detail="This belongs below reuse-oriented options unless the current outputs are actually wrong or incomplete.",
                        effect_on_recommendation="keep_below_reuse_and_gap_filling_options",
                    )
                ],
                tradeoffs=[
                    "This repeats work for the current stage even if most downstream outputs are otherwise reusable.",
                ],
                when_not_to_choose="Skip this when the existing outputs look reusable and the real need is only one downstream branch or interpretation.",
            )
        )
    if "rerun_full_pipeline" in rerun_choices:
        add_card(
            _non_command_next_step_card(
                card_id="rerun_full_pipeline_only_for_clean_rebuild",
                title="Use a full rerun only when you want a clean rebuild in a new output directory",
                why=str(rerun_choices["rerun_full_pipeline"].get("when_to_choose", "")),
                required_inputs=[
                    "Raw FASTQ inputs, a fresh output directory, and the correct reference index",
                ],
                expected_result="A clean end-to-end rebuilt analysis tree.",
                priority=90,
                posture="conditional",
                ranking_reasons=[
                    _reason_card(
                        reason_id="full_rerun_is_last_resort",
                        priority=90,
                        category="rerun",
                        detail="A full rerun should stay near the bottom unless the user explicitly wants a clean rebuild or the existing outputs are unusable.",
                        effect_on_recommendation="keep_as_last_resort",
                    )
                ],
                tradeoffs=[
                    "This is the most expensive option in time and compute and usually needs a fresh output directory.",
                ],
                when_not_to_choose="Skip this when most of the expensive intermediate or downstream outputs are already acceptable.",
            )
        )

    return sorted(cards, key=lambda item: (int(item.get("priority", 999)), str(item.get("id", ""))))

def _next_step_reasoning_surface(
    map_payload: Dict[str, Any],
    current_state_assessment: Dict[str, Any],
    next_step_cards: List[Dict[str, Any]],
) -> Dict[str, Any]:
    scenario = map_payload.get("scenario", {}) if isinstance(map_payload.get("scenario", {}), dict) else {}
    scenario_id = str(scenario.get("id") or current_state_assessment.get("directory_profile") or "unknown")
    if scenario_id in {"downstream_complete", "downstream_partial"}:
        primary_decision_frame = (
            "Explain the reuse-versus-add-one-more-step decision before presenting any rerun path."
        )
    elif scenario_id == "tpm_ready":
        primary_decision_frame = (
            "Explain that the matrix stage is already usable, then rank focused downstream analyses above upstream work."
        )
    elif scenario_id == "upstream_partial":
        primary_decision_frame = (
            "Explain that the directory is resumable, then rank resume-oriented steps above restart-oriented ones."
        )
    elif scenario_id == "raw_fastq_only":
        primary_decision_frame = (
            "Explain that the main decision is which workflow entrypoint to launch from raw input."
        )
    else:
        primary_decision_frame = (
            "Explain uncertainty first, then present the safest narrowed options before any broad workflow."
        )

    ranking_criteria = [
        {
            "id": "reuse_before_rerun_when_possible",
            "detail": "Prefer options that reuse good existing outputs before options that repeat broad computation.",
        },
        {
            "id": "fill_specific_gaps_before_broad_bundles",
            "detail": "When the directory is already far downstream, rank missing focused branches above bundled reruns.",
        },
        {
            "id": "make_external_provenance_explicit",
            "detail": "If external results are present, explain the provenance choice instead of silently treating them as native outputs.",
        },
        {
            "id": "name_detected_inputs_when_available",
            "detail": "When a card already includes detected input candidates, name those concrete files or directories instead of describing the input generically.",
        },
    ]
    if any(str(item.get("command") or "") in {"tme_cluster", "nmf"} for item in next_step_cards if isinstance(item, dict)):
        ranking_criteria.append(
            {
                "id": "confirm_clustering_matrix_before_execution",
                "detail": "For clustering, confirm which detected matrix to use before execution; prefer tutorial-style CIBERSORT inputs when available, and do not auto-use a very wide signature matrix.",
            }
        )

    return {
        "primary_decision_frame": primary_decision_frame,
        "ranking_criteria": ranking_criteria,
        "option_ids_in_priority_order": [str(item.get("id")) for item in next_step_cards if item.get("id")],
        "llm_recommendation_contract": {
            "compose_recommendations_in_your_own_words": True,
            "explain_ranking_before_listing_commands": True,
            "quote_card_titles_only_when_useful": False,
            "connect_each_option_to_inputs_and_outputs": True,
            "name_detected_files_or_directories_when_present": True,
            "use_project_context_notes_to_explain_builtin_defaults": True,
            "use_ranking_reasons_and_tradeoffs_instead_of_parroting_one_card_field": True,
        },
    }
