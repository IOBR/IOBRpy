"""Checklist construction and downstream command suggestions.

Runtime hooks stay on the original module to preserve its public integration API.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Callable, Dict, Iterable, List, Optional, Set, Tuple

from . import pipeline_map as _host


def _has_salmon_tpm_like_evidence(strong_evidence: Dict[str, List[str]]) -> bool:
    for evidence in strong_evidence.get("salmon_merge", []):
        if "tpm" in evidence.lower():
            return True
    return False

def _localized_group_value(group: Dict[str, Any], key: str, language: str = "en") -> str:
    if language == "zh":
        return group.get(f"{key}_zh", group.get(key, ""))
    return group.get(key, "")

def _agent_term_tokens(text: str) -> List[str]:
    tokens: List[str] = []
    current: List[str] = []
    for char in text:
        if char.isalnum():
            current.append(char.lower())
        else:
            if current:
                tokens.append("".join(current))
                current = []
    if current:
        tokens.append("".join(current))
    return tokens

def _dedupe_terms(terms: Iterable[str], *, limit: int = 12) -> List[str]:
    deduped: List[str] = []
    seen: Set[str] = set()
    for term in terms:
        cleaned = str(term).strip()
        if not cleaned:
            continue
        lowered = cleaned.lower()
        if lowered in seen:
            continue
        seen.add(lowered)
        deduped.append(cleaned)
        if len(deduped) >= limit:
            break
    return deduped

def _checklist_marker(checked: bool, status: str) -> str:
    if status == "external":
        return "⚠"
    if status in {"partial", "inferred_existing"}:
        return "△"
    return "✓" if checked else "[ ]"

def _workflow_checklist(
    completed: Set[str],
    strong_evidence: Dict[str, List[str]],
    external_analysis_hints: List[Dict[str, Any]],
    deconvolution_methods: Dict[str, Any],
    stage_index: Dict[str, Dict[str, Any]],
) -> List[Dict[str, Any]]:
    checklist: List[Dict[str, Any]] = []
    external_ids = {item.get("id") for item in external_analysis_hints}

    for group in _host._WORKFLOW_CHECKLIST_GROUPS:
        stage_ids = group.get("stage_ids", [])
        matched_stage_ids = [stage_id for stage_id in stage_ids if stage_id in completed]
        pending_stage_ids = [stage_id for stage_id in stage_ids if stage_id not in completed]
        external_hint_ids = group.get("external_hint_ids", [])
        matched_external_hint_ids = [hint_id for hint_id in external_hint_ids if hint_id in external_ids]
        matched_stage_labels = _host._ordered_labels(matched_stage_ids, stage_index)
        matched_stage_labels_zh = _host._ordered_labels(matched_stage_ids, stage_index, language="zh")
        pending_stage_labels = _host._ordered_labels(pending_stage_ids, stage_index)
        pending_stage_labels_zh = _host._ordered_labels(pending_stage_ids, stage_index, language="zh")

        checked = bool(matched_stage_ids or matched_external_hint_ids)
        if group["id"] == "tpm_matrix_ready" and _has_salmon_tpm_like_evidence(strong_evidence):
            checked = True

        status = "completed" if checked else "pending"
        if group["id"] == "immune_deconvolution":
            detected_labels = deconvolution_methods.get("detected_labels", [])
            missing_labels = deconvolution_methods.get("missing_labels", [])
            detected_count = deconvolution_methods.get("detected_count", 0)
            total_supported = deconvolution_methods.get("total_supported", 0)
            default_missing_labels = deconvolution_methods.get("default_bundle_missing_labels", missing_labels)
            optional_detected_labels = deconvolution_methods.get("optional_detected_labels", [])
            optional_missing_labels = deconvolution_methods.get("optional_missing_labels", [])
            optional_detected_text = ", ".join(optional_detected_labels)
            optional_missing_text = ", ".join(optional_missing_labels)
            optional_note = ""
            optional_note_zh = ""
            if optional_detected_labels:
                optional_note = f" Optional standalone deconvolution already detected: {optional_detected_text}."
                optional_note_zh = f" 已检测到独立可选反卷积方法：{'、'.join(optional_detected_labels)}。"
            elif optional_missing_labels:
                optional_note = (
                    f" Optional standalone deconvolution such as {optional_missing_text} "
                    "must be run separately; it is not run by tme_profile/runall."
                )
                optional_note_zh = (
                    f" 独立可选反卷积方法（如 {'、'.join(optional_missing_labels)}）需要单独运行；"
                    "不由 tme_profile/runall 自动运行。"
                )
            if detected_count:
                checked = True
                status = "completed" if not missing_labels else "partial"
                detected_text = ", ".join(detected_labels)
                detected_text_zh = "、".join(detected_labels)
                missing_text_zh = "、".join(missing_labels)
                default_missing_text = ", ".join(default_missing_labels)
                default_missing_text_zh = "、".join(default_missing_labels)
                default_gap_note = (
                    f" Default bundled methods still missing: {default_missing_text}."
                    if default_missing_labels
                    else ""
                )
                default_gap_note_zh = (
                    f" 默认 bundle 方法仍缺少：{default_missing_text_zh}。"
                    if default_missing_labels
                    else ""
                )
                if missing_labels:
                    text = (
                        f"Detected {detected_count} of {total_supported} immune-deconvolution methods: "
                        f"{detected_text}. Still available to run: {', '.join(missing_labels)}."
                        f"{default_gap_note}"
                        f"{optional_note}"
                    )
                    text_zh = (
                        f"已检测到 {detected_count}/{total_supported} 个免疫反卷积方法："
                        f"{detected_text_zh}。仍可继续运行：{missing_text_zh}。"
                        f"{default_gap_note_zh}"
                        f"{optional_note_zh}"
                    )
                else:
                    text = (
                        f"All {total_supported} immune-deconvolution methods were detected: "
                        f"{detected_text}.{optional_note}"
                    )
                    text_zh = (
                        f"已检测到全部 {total_supported} 个免疫反卷积方法："
                        f"{detected_text_zh}。{optional_note_zh}"
                    )
            else:
                if optional_detected_labels:
                    checked = True
                    status = "partial"
                    text = (
                        "Only optional standalone deconvolution output was detected: "
                        f"{optional_detected_text}. Default bundled methods still available to run: "
                        f"{', '.join(missing_labels)}."
                    )
                    text_zh = (
                        f"仅检测到独立可选反卷积输出：{'、'.join(optional_detected_labels)}。"
                        f"默认 bundle 方法仍可运行：{'、'.join(missing_labels)}。"
                    )
                else:
                    checked = False
                    status = "pending"
                    text = (
                        "No immune-deconvolution outputs were confirmed yet. "
                        f"Supported methods include: {', '.join(missing_labels)}."
                        f" Default bundled methods include: {', '.join(default_missing_labels)}."
                        f"{optional_note}"
                    )
                    text_zh = (
                        "尚未确认免疫反卷积输出。"
                        f"支持的方法包括：{'、'.join(missing_labels)}。"
                        f"默认 bundle 方法包括：{'、'.join(default_missing_labels)}。"
                        f"{optional_note_zh}"
                    )
        elif matched_external_hint_ids and not matched_stage_ids and group.get("external_text"):
            status = "external"
            text = group["external_text"]
            text_zh = _localized_group_value(group, "external_text", "zh")
        elif checked and group.get("partial_text") and 0 < len(matched_stage_ids) < len(stage_ids):
            status = "partial"
            text = group["partial_text"]
            text_zh = _localized_group_value(group, "partial_text", "zh")
        elif checked:
            status = "completed"
            text = group["completed_text"]
            text_zh = _localized_group_value(group, "completed_text", "zh")
        else:
            status = "pending"
            text = group["pending_text"]
            text_zh = _localized_group_value(group, "pending_text", "zh")

        if status == "partial":
            detail_bits: List[str] = []
            detail_bits_zh: List[str] = []
            if matched_stage_labels:
                detail_bits.append(f"Completed in this section: {', '.join(matched_stage_labels)}.")
            if matched_stage_labels_zh:
                detail_bits_zh.append(f"这一部分已完成：{'、'.join(matched_stage_labels_zh)}。")
            if pending_stage_labels:
                detail_bits.append(f"Still not confirmed: {', '.join(pending_stage_labels)}.")
            if pending_stage_labels_zh:
                detail_bits_zh.append(f"这一部分尚未确认：{'、'.join(pending_stage_labels_zh)}。")
            if detail_bits:
                text = f"{text} {' '.join(detail_bits)}"
            if detail_bits_zh:
                text_zh = f"{text_zh} {' '.join(detail_bits_zh)}"

        checklist.append(
            {
                "id": group["id"],
                "checked": checked,
                "marker": "✓" if checked else "[ ]",
                "label": group["label"],
                "label_zh": _localized_group_value(group, "label", "zh"),
                "status": status,
                "text": text,
                "text_zh": text_zh,
                "details": group["details"],
                "details_zh": _localized_group_value(group, "details", "zh"),
                "matched_stage_ids": matched_stage_ids,
                "pending_stage_ids": pending_stage_ids,
                "matched_stage_labels": matched_stage_labels,
                "matched_stage_labels_zh": matched_stage_labels_zh,
                "pending_stage_labels": pending_stage_labels,
                "pending_stage_labels_zh": pending_stage_labels_zh,
                "matched_external_hint_ids": matched_external_hint_ids,
            }
        )
    return checklist

def _resolve_supported_weak_stages(
    strong_detected: Set[str],
    weak_detected: Set[str],
    stage_index: Dict[str, Dict[str, Any]],
) -> Set[str]:
    supported: Set[str] = set()
    changed = True
    while changed:
        changed = False
        support_base = _host._closure_with_implies(strong_detected | supported, stage_index)
        for stage_id in weak_detected:
            if stage_id in strong_detected or stage_id in supported:
                continue
            if stage_id in _host._WEAK_STAGE_REQUIRES_CONTENT:
                continue
            implied = set(stage_index.get(stage_id, {}).get("implies", []))
            if implied and implied.intersection(support_base):
                supported.add(stage_id)
                changed = True
    return supported

def _stage_confidence(
    stage_id: str,
    strong_detected: Set[str],
    supported_weak: Set[str],
    completed: Set[str],
) -> str:
    if stage_id in strong_detected:
        return "high"
    if stage_id in supported_weak:
        return "medium"
    if stage_id in completed:
        return "inferred"
    return "none"

def _stage_completion_rows(
    rules: Dict[str, Any],
    stage_index: Dict[str, Dict[str, Any]],
    strong_detected: Set[str],
    supported_weak: Set[str],
    completed: Set[str],
    strong_evidence: Dict[str, List[str]],
    weak_evidence: Dict[str, List[str]],
) -> List[Dict[str, Any]]:
    rows: List[Dict[str, Any]] = []
    for stage in rules.get("stages", []):
        stage_id = stage["id"]
        confidence = _stage_confidence(stage_id, strong_detected, supported_weak, completed)
        copy = _host._stage_copy(stage_id, stage_index)
        rows.append(
            {
                "id": stage_id,
                "label": copy["label"],
                "label_zh": copy["label_zh"],
                "technical_label": stage.get("technical_label", stage["id"]),
                "group": stage.get("group"),
                "completed": stage_id in completed,
                "detected_directly": stage_id in strong_detected or stage_id in supported_weak,
                "confidence": confidence,
                "done_text": copy["done_text"],
                "done_text_zh": copy["done_text_zh"],
                "pending_text": copy["pending_text"],
                "pending_text_zh": copy["pending_text_zh"],
                "description": copy["description"],
                "description_zh": copy["description_zh"],
                "next_text": copy["next_text"],
                "next_text_zh": copy["next_text_zh"],
                "evidence": {
                    "strong": strong_evidence.get(stage_id, []),
                    "weak": weak_evidence.get(stage_id, []),
                },
                "roadmap_node": _host._STAGE_TO_NODE.get(stage_id, copy["label"]),
            }
        )
    return rows

def _infer_next_stage_ids(completed: Set[str]) -> List[str]:
    if "tpm_matrix" in completed:
        next_ids: List[str] = []
        if "signature_scoring" not in completed:
            next_ids.append("signature_scoring")
        if "deconvolution" not in completed:
            next_ids.append("deconvolution")
        if "ligand_receptor" not in completed:
            next_ids.append("ligand_receptor")
        if "deconvolution" in completed and "clustering" not in completed:
            next_ids.append("clustering")
        return next_ids
    if (
        "raw_fastq" in completed
        and "fastq_qc" not in completed
        and not completed.intersection(
            {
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
            }
        )
    ):
        return ["fastq_qc", "trust4"]
    if "salmon_quant" in completed and "salmon_merge" not in completed:
        return ["salmon_merge"]
    if "salmon_merge" in completed and "prepare_salmon" not in completed:
        return ["prepare_salmon"]
    if "star_quant" in completed and "star_merge" not in completed:
        return ["star_merge"]
    if "star_merge" in completed and "count2tpm" not in completed:
        return ["count2tpm"]
    if "fastq_qc" in completed and "tpm_matrix" not in completed:
        if "salmon_quant" not in completed:
            return ["salmon_quant", "star_quant", "trust4"]
        if "star_quant" not in completed:
            return ["star_quant", "trust4"]
    return []

def _infer_suggested_commands(completed: Set[str], next_stage_ids: List[str]) -> List[str]:
    if "tpm_matrix" in completed and not any(
        stage in completed for stage in ("signature_scoring", "deconvolution", "ligand_receptor")
    ):
        return [_host._NEXT_COMMANDS["tme_profile"]]

    commands: List[str] = []
    for stage_id in next_stage_ids:
        if stage_id == "signature_scoring":
            commands.append(_host._NEXT_COMMANDS["tme_profile"])
            continue
        command = _host._NEXT_COMMANDS.get(stage_id)
        if command and command not in commands:
            commands.append(command)
    return commands

_RESOURCE_SENSITIVE_PARAMETER_NAMES = {
    "threads",
    "num_threads",
    "parallel_size",
    "num_processes",
    "batch_size",
    "t",
    "j",
}

def _command_id_from_invocation(invocation: str) -> Optional[str]:
    tokens = str(invocation).split()
    for token in tokens:
        if token in {"iobrpy-cli", "iobrpy"}:
            continue
        if token.startswith("-"):
            continue
        return token
    return None

def _agent_command_hint(command_id: str) -> Dict[str, Any]:
    return dict(_host.load_agent_parameter_hints().get("commands", {}).get(command_id, {}))

def _agent_command_template(command_id: str) -> str:
    hint = _agent_command_hint(command_id)
    template = hint.get("command_template")
    if isinstance(template, str) and template.strip():
        return template
    for command in _host._NEXT_COMMANDS.values():
        if _command_id_from_invocation(command) == command_id:
            return command
    return f"iobrpy {command_id} <parameters>"

def _fallback_parameter_placeholder(name: str, param_type: Optional[str]) -> str:
    if param_type == "path":
        return f"path_{name}"
    if param_type == "choice":
        return f"{name}_choice"
    return name

def _parameter_hints_for_command(command_id: str) -> List[Dict[str, Any]]:
    spec = _host.load_iobrpy_required_params().get(command_id, {})
    if not isinstance(spec, dict):
        return []
    command_hint = _agent_command_hint(command_id)
    overrides = command_hint.get("parameter_overrides", {})
    if not isinstance(overrides, dict):
        overrides = {}

    required = list(spec.get("required", []) or [])
    optional = list(spec.get("optional", []) or [])
    known_params = required + [name for name in optional if name not in required]
    priority = command_hint.get("priority_parameters")
    if not isinstance(priority, list) or not priority:
        priority = required + [
            name
            for name in optional
            if name in _RESOURCE_SENSITIVE_PARAMETER_NAMES or name in spec.get("choices", {})
        ]

    cli_flags = spec.get("cli_flags", {}) if isinstance(spec.get("cli_flags"), dict) else {}
    param_types = spec.get("param_types", {}) if isinstance(spec.get("param_types"), dict) else {}
    param_hints = spec.get("param_hints", {}) if isinstance(spec.get("param_hints"), dict) else {}
    choices = spec.get("choices", {}) if isinstance(spec.get("choices"), dict) else {}
    defaults = spec.get("optional_defaults", {}) if isinstance(spec.get("optional_defaults"), dict) else {}

    hints: List[Dict[str, Any]] = []
    for name in priority:
        if name not in known_params:
            continue
        override = overrides.get(name, {})
        if not isinstance(override, dict):
            override = {}
        base_hint = param_hints.get(name, {}) if isinstance(param_hints.get(name), dict) else {}
        param_type = param_types.get(name)
        hint = {
            "name": name,
            "flag": cli_flags.get(name),
            "required": name in required,
            "type": param_type,
            "placeholder": override.get("placeholder") or _fallback_parameter_placeholder(name, param_type),
            "prompt_zh": override.get("prompt_zh") or base_hint.get("zh"),
            "prompt_en": override.get("prompt_en") or base_hint.get("en"),
            "choices": choices.get(name),
            "default": defaults.get(name),
            "resource_sensitive": name in _RESOURCE_SENSITIVE_PARAMETER_NAMES
            or bool(override.get("resource_sensitive")),
            "contextual_placeholders": override.get("contextual_placeholders"),
        }
        hints.append({key: value for key, value in hint.items() if value not in (None, [], {})})
    return hints

def _suggested_command_detail(command: str, command_id: Optional[str] = None) -> Dict[str, Any]:
    resolved_command_id = command_id or _command_id_from_invocation(command) or ""
    spec = _host.load_iobrpy_required_params().get(resolved_command_id, {})
    command_hint = _agent_command_hint(resolved_command_id)
    detail = {
        "command_id": resolved_command_id,
        "command": command,
        "command_template": command_hint.get("command_template") or command,
        "summary": spec.get("function_summary", {}).get("en") if isinstance(spec, dict) else None,
        "summary_zh": spec.get("function_summary", {}).get("zh") if isinstance(spec, dict) else None,
        "parameter_hints": _parameter_hints_for_command(resolved_command_id),
        "parameter_groups": command_hint.get("parameter_groups"),
        "parameter_source": "src/iobrpy/RAG_MCP/iobrpy_required_params.json",
        "agent_hint_source": "src/iobrpy/RAG_MCP/iobrpy_agent_parameter_hints.json",
    }
    return {key: value for key, value in detail.items() if value not in (None, [], {})}

def _suggested_command_details(commands: List[str]) -> List[Dict[str, Any]]:
    details: List[Dict[str, Any]] = []
    seen: Set[str] = set()
    for command in commands:
        command_id = _command_id_from_invocation(command)
        if not command_id:
            continue
        key = f"{command_id}\0{command}"
        if key in seen:
            continue
        seen.add(key)
        details.append(_suggested_command_detail(command, command_id))
    return details

def _missing_downstream_suggestion(
    suggestion_id: str,
    command_id: str,
    *,
    label: str,
    label_zh: str,
    reason: str,
    reason_zh: str,
    missing_analysis_ids: List[str],
    missing_analysis_labels: List[str],
    missing_analysis_labels_zh: Optional[List[str]] = None,
    notes: Optional[List[str]] = None,
    notes_zh: Optional[List[str]] = None,
) -> Dict[str, Any]:
    command = _agent_command_template(command_id)
    return {
        "id": suggestion_id,
        "command_id": command_id,
        "label": label,
        "label_zh": label_zh,
        "reason": reason,
        "reason_zh": reason_zh,
        "missing_analysis_ids": missing_analysis_ids,
        "missing_analysis_labels": missing_analysis_labels,
        "missing_analysis_labels_zh": missing_analysis_labels_zh or missing_analysis_labels,
        "suggested_commands": [command],
        "suggested_command_details": [_suggested_command_detail(command, command_id)],
        "notes": notes or [],
        "notes_zh": notes_zh or [],
    }

def _missing_downstream_analysis_suggestions(
    completed: Set[str],
    deconvolution_methods: Dict[str, Any],
) -> List[Dict[str, Any]]:
    suggestions: List[Dict[str, Any]] = []
    if "tpm_matrix" in completed:
        default_missing_ids = list(deconvolution_methods.get("default_bundle_missing_ids", []) or [])
        default_missing_labels = list(deconvolution_methods.get("default_bundle_missing_labels", []) or [])
        optional_missing_ids = list(deconvolution_methods.get("optional_missing_ids", []) or [])
        optional_missing_labels = list(deconvolution_methods.get("optional_missing_labels", []) or [])

        tme_profile_missing_ids: List[str] = []
        tme_profile_missing_labels: List[str] = []
        tme_profile_missing_labels_zh: List[str] = []
        if "signature_scoring" not in completed:
            tme_profile_missing_ids.append("signature_scoring")
            tme_profile_missing_labels.append("Signature scoring")
            tme_profile_missing_labels_zh.append("特征集评分")
        if default_missing_ids:
            tme_profile_missing_ids.extend(default_missing_ids)
            tme_profile_missing_labels.extend(default_missing_labels)
            tme_profile_missing_labels_zh.extend(default_missing_labels)
        if "ligand_receptor" not in completed:
            tme_profile_missing_ids.append("ligand_receptor")
            tme_profile_missing_labels.append("Ligand-receptor analysis")
            tme_profile_missing_labels_zh.append("配体-受体分析")

        if tme_profile_missing_ids:
            suggestions.append(
                _missing_downstream_suggestion(
                    "fill_tme_profile_default_bundle",
                    "tme_profile",
                    label="Fill missing default TME profile analyses",
                    label_zh="补齐默认 TME profile 下游分析",
                    reason="A TPM matrix is available and one or more default tme_profile/runall downstream outputs are missing.",
                    reason_zh="已检测到 TPM 矩阵，且默认 tme_profile/runall 下游结果仍有缺失。",
                    missing_analysis_ids=tme_profile_missing_ids,
                    missing_analysis_labels=tme_profile_missing_labels,
                    missing_analysis_labels_zh=tme_profile_missing_labels_zh,
                    notes_zh=[
                        "tme_profile 默认补齐 signature scoring、CIBERSORT、EPIC、quanTIseq、MCPcounter、ESTIMATE、IPS 和 LR_cal 相关结果。",
                        "BayesPrism 是独立可选分支，不由 tme_profile/runall 自动运行；如缺失会单独列为建议。",
                    ],
                    notes=[
                        "tme_profile fills the default signature scoring, CIBERSORT, EPIC, quanTIseq, MCPcounter, ESTIMATE, IPS, and LR_cal outputs.",
                        "BayesPrism is a standalone optional branch and is not run automatically by tme_profile/runall; list it separately when missing.",
                    ],
                )
            )

        if "bayesprism" in optional_missing_ids:
            bayes_label = "BayesPrism"
            bayes_index = optional_missing_ids.index("bayesprism")
            if bayes_index < len(optional_missing_labels):
                bayes_label = optional_missing_labels[bayes_index]
            suggestions.append(
                _missing_downstream_suggestion(
                    "run_bayesprism",
                    "bayesprism",
                    label="Run standalone BayesPrism deconvolution",
                    label_zh="运行独立 BayesPrism 反卷积",
                    reason="BayesPrism is an immune deconvolution method, but it is a standalone optional branch outside the default tme_profile/runall bundle.",
                    reason_zh="BayesPrism 也是免疫反卷积方法，但属于独立可选分支，不在默认 tme_profile/runall 六方法包里。",
                    missing_analysis_ids=["bayesprism"],
                    missing_analysis_labels=[bayes_label],
                    missing_analysis_labels_zh=[bayes_label],
                    notes_zh=[
                        "如果不使用自定义单细胞参考，只需要确认 input、output 和 threads。",
                        "如果使用自定义单细胞参考，需要同时确认 sc_dat、cell_state_labels、cell_type_labels 和 key。",
                    ],
                    notes=[
                        "If you are not using a custom single-cell reference, only confirm input, output, and threads.",
                        "If you use a custom single-cell reference, confirm sc_dat, cell_state_labels, cell_type_labels, and key together.",
                    ],
                )
            )

        if "clustering" not in completed:
            suggestions.append(
                _missing_downstream_suggestion(
                    "run_tme_cluster",
                    "tme_cluster",
                    label="Run TME subtype / clustering analysis",
                    label_zh="运行 TME 亚型 / 聚类分析",
                    reason="A TPM-ready downstream context exists, but no TME clustering result was detected.",
                    reason_zh="已进入可做下游分析的状态，但未检测到 TME 聚类/亚型结果。",
                    missing_analysis_ids=["clustering"],
                    missing_analysis_labels=["TME subtype / clustering analysis"],
                    missing_analysis_labels_zh=["TME 亚型 / 聚类分析"],
                    notes_zh=["聚类输入通常应选择已有的 deconvo_merged.csv、CIBERSORT 结果或 signature score 矩阵。"],
                    notes=[
                        "The clustering input is usually an existing deconvo_merged.csv file, a CIBERSORT result, or a signature score matrix."
                    ],
                )
            )

    if "hla_typing" not in completed:
        suggestions.append(
            _missing_downstream_suggestion(
                "run_hla_typing",
                "hla_typing",
                label="Run HLA typing",
                label_zh="运行 HLA 分型",
                reason="No merged iobrpy HLA typing result was detected.",
                reason_zh="未检测到 iobrpy HLA 分型合并结果。",
                missing_analysis_ids=["hla_typing"],
                missing_analysis_labels=["HLA typing"],
                missing_analysis_labels_zh=["HLA 分型"],
                notes_zh=["需要确认 BAM 输入目录、参考基因组版本 hg19/hg38、输出目录和线程数。"],
                notes=["Confirm the BAM input directory, hg19/hg38 reference genome version, output directory, and thread count."],
            )
        )

    if "trust4" not in completed:
        suggestions.append(
            _missing_downstream_suggestion(
                "run_trust4",
                "trust4",
                label="Run iobrpy TRUST4 TCR/BCR repertoire analysis",
                label_zh="运行 iobrpy TRUST4 TCR/BCR 库分析",
                reason="No iobrpy TRUST4 repertoire result was detected.",
                reason_zh="未检测到 iobrpy TRUST4 TCR/BCR 库分析结果。",
                missing_analysis_ids=["trust4"],
                missing_analysis_labels=["TCR/BCR repertoire analysis"],
                missing_analysis_labels_zh=["TCR/BCR 库分析"],
                notes_zh=["TRUST4 输入模式四选一：BAM、R1/R2、单端 reads，或 FASTQ 目录。"],
                notes=["Choose exactly one TRUST4 input mode: BAM, R1/R2, single-end reads, or a FASTQ directory."],
            )
        )

    return suggestions

def _extend_suggested_commands(
    base_commands: List[str],
    missing_downstream_suggestions: List[Dict[str, Any]],
) -> List[str]:
    commands = list(base_commands)
    for suggestion in missing_downstream_suggestions:
        for command in suggestion.get("suggested_commands", []):
            if command not in commands:
                commands.append(command)
    return commands

def _enrich_scenario_with_command_details(scenario: Dict[str, Any]) -> Dict[str, Any]:
    enriched = dict(scenario)
    choice_details: List[Dict[str, Any]] = []
    for item in enriched.get("choice_details", []):
        if not isinstance(item, dict):
            continue
        updated = dict(item)
        suggested_commands = updated.get("suggested_commands", [])
        if suggested_commands:
            updated["suggested_command_details"] = _suggested_command_details(suggested_commands)
        choice_details.append(updated)
    enriched["choice_details"] = choice_details
    return enriched

def _infer_decision_prompt(completed: Set[str], next_stage_ids: List[str], current_label: str) -> str:
    if "tpm_matrix" in completed:
        if any(stage in completed for stage in ("signature_scoring", "deconvolution", "ligand_receptor", "clustering")):
            return (
                f"Detected existing downstream TME outputs around {current_label}. "
                "Continue from the current results by filling in missing analyses unless you explicitly want a rerun."
            )
        return (
            "Detected a TPM-ready state. Continue with downstream TME analysis rather than rerunning FASTQ quantification "
            "unless you need a different quantification mode or reference."
        )
    if next_stage_ids and any(stage in completed for stage in ("fastq_qc", "salmon_quant", "salmon_merge", "star_quant", "star_merge")):
        return (
            f"Detected intermediate analysis outputs up to {current_label}. "
            "Choose whether to continue from the current stage, rerun this stage, or rerun the full pipeline in a fresh output directory."
        )
    if "raw_fastq" in completed:
        return (
            "Detected raw FASTQ input. Start from runall, or choose a side workflow such as TRUST4 if you only want immune repertoire outputs."
        )
    return (
        "The directory could not be placed on the IOBRpy roadmap confidently. Use recommend plus commands/help to choose the next workflow."
    )

def _infer_resume_recommendation(completed: Set[str]) -> bool:
    return any(
        stage in completed
        for stage in (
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
        )
    )

def _roadmap_links(rules: Dict[str, Any]) -> Dict[str, Optional[str]]:
    roadmap = rules.get("roadmap", {})
    local_doc = roadmap.get("local_doc")
    local_path: Optional[str] = None
    if local_doc:
        candidate = Path(_host.__file__).resolve().parents[3] / local_doc
        if candidate.exists():
            local_path = str(candidate)
    return {
        "title": roadmap.get("title", "IOBRpy workflow"),
        "url": roadmap.get("url"),
        "local_doc": local_path,
    }

def _agent_fallback_targets(
    workflow_checklist: List[Dict[str, Any]],
    function_detections: List[Dict[str, Any]],
) -> List[Dict[str, Any]]:
    detection_by_id = {item["id"]: item for item in function_detections}
    targets: List[Dict[str, Any]] = []

    for item in workflow_checklist:
        if item.get("status") == "completed":
            continue

        related_specs = [
            spec
            for spec in _host._FUNCTION_DETECTION_SPECS
            if set(spec.get("stage_ids", [])).intersection(item.get("matched_stage_ids", []) + item.get("pending_stage_ids", []))
        ]
        related_function_ids = [spec["id"] for spec in related_specs]
        related_function_labels = [spec["label"] for spec in related_specs]
        confirmed_function_ids = [
            function_id
            for function_id in related_function_ids
            if detection_by_id.get(function_id, {}).get("status") == "confirmed_by_content"
        ]
        likely_function_ids = [
            function_id
            for function_id in related_function_ids
            if detection_by_id.get(function_id, {}).get("status") in {"likely_iobrpy_result", "reusable_result"}
        ]
        filename_patterns = _dedupe_terms(
            pattern
            for spec in related_specs
            for pattern in spec.get("patterns", [])
        )
        search_terms = _dedupe_terms(
            list(_host._AGENT_FALLBACK_TERM_OVERRIDES.get(item["id"], []))
            + item.get("matched_stage_ids", [])
            + item.get("pending_stage_ids", [])
            + related_function_ids
            + related_function_labels
            + _agent_term_tokens(item.get("label", ""))
        )
        bucket_hint = "external_tool_results" if item.get("status") == "external" else "agent_inferred_existing_results"
        targets.append(
            {
                "id": item["id"],
                "label": item.get("label"),
                "label_zh": item.get("label_zh", item.get("label")),
                "status": item.get("status"),
                "bucket_hint": bucket_hint,
                "search_terms": search_terms,
                "filename_patterns": filename_patterns,
                "related_stage_ids": _host._dedupe_matches(item.get("matched_stage_ids", []) + item.get("pending_stage_ids", [])),
                "related_function_ids": related_function_ids,
                "related_function_labels": related_function_labels,
                "confirmed_related_function_ids": confirmed_function_ids,
                "likely_related_function_ids": likely_function_ids,
            }
        )

    return targets

def _agent_fallback_payload(
    workflow_checklist: List[Dict[str, Any]],
    function_detections: List[Dict[str, Any]],
    external_analysis_hints: List[Dict[str, Any]],
    scan_meta: Dict[str, Any],
    likely_iobrpy_functions: List[str],
    reusable_result_functions: List[str],
) -> Dict[str, Any]:
    reason_ids: List[str] = []
    if scan_meta.get("scan_retry_recommended"):
        reason_ids.append("scan_limited")
    if external_analysis_hints:
        reason_ids.append("external_results_present")
    if likely_iobrpy_functions:
        reason_ids.append("likely_iobrpy_results_need_review")
    if reusable_result_functions:
        reason_ids.append("reusable_results_need_review")
    if any(item.get("status") in {"partial", "external"} for item in workflow_checklist):
        reason_ids.append("ambiguous_checklist_sections")

    recommended = bool(reason_ids)
    summary = (
        "Use agent fallback investigation when map still appears to miss existing outputs, especially after the automatic scan retry. "
        "Search targeted subdirectories, inspect a few candidate file headers, and separate findings into confirmed IOBRpy results, agent-inferred existing results, and external-tool results."
    )
    summary_zh = (
        "当 map 在自动重扫后仍然看起来漏掉已有结果时，使用 agent 的兜底调查模式。"
        "对目标子目录做定向搜索，抽样查看候选文件头部，并把发现分成 IOBRpy 已确认结果、Agent 推断的已有结果、外部工具结果 三类。"
    )

    return {
        "recommended": recommended,
        "reason_ids": reason_ids,
        "summary": summary,
        "summary_zh": summary_zh,
        "trigger_when": [
            "map output still conflicts with the user's statement about existing TPM, HLA, TCR/BCR, or tme_profile-like outputs",
            "scan_warning remains after the automatic retry",
            "the directory contains external or likely-iobrpy-like results that are not yet confirmed natively",
        ],
        "trigger_when_zh": [
            "map 结果仍然和用户声明的已有 TPM、HLA、TCR/BCR 或 tme_profile 类输出相冲突",
            "自动重扫后仍然存在 scan_warning",
            "目录中存在外部结果或疑似 IOBRpy 结果，但尚未被原生规则确认",
        ],
        "actions": [
            "Search the path for target-specific search_terms and filename_patterns instead of relying only on the checklist negative result",
            "Preview a few candidate files to decide whether they are native IOBRpy outputs, nonstandard existing results, or external-tool results",
            "Report findings under the three result buckets without mixing inferred or external results into the confirmed IOBRpy bucket",
        ],
        "actions_zh": [
            "不要只依赖 checklist 的未完成结论，而是按 investigation_targets 里的 search_terms 和 filename_patterns 去定向搜索",
            "抽样预览几个候选文件，判断它们属于 IOBRpy 原生输出、非标准已有结果，还是外部工具结果",
            "汇报时严格使用三类结果桶，不要把推断结果或外部结果混进 IOBRpy 已确认结果里",
        ],
        "result_buckets": list(_host._AGENT_FALLBACK_RESULT_BUCKETS),
        "investigation_targets": _agent_fallback_targets(workflow_checklist, function_detections),
    }
