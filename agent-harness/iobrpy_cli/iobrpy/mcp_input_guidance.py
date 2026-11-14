"""Existing-input candidates and recovery planning.

Runtime hooks stay on the original module to preserve its public integration API.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

from . import mcp_server as _host


def _extract_command_name_from_invocation(text: str) -> Optional[str]:
    if not isinstance(text, str) or not text.strip():
        return None
    for token in text.strip().split():
        if token in {"iobrpy-cli", "iobrpy"}:
            continue
    parts = text.strip().split()
    for idx, token in enumerate(parts[:-1]):
        if token in {"iobrpy-cli", "iobrpy"}:
            candidate = parts[idx + 1].strip()
            if candidate in {tool["name"] for tool in _host.get_native_tools()}:
                return candidate
    return None

def _required_parameter_cards(meta: Dict[str, Any]) -> List[Dict[str, Any]]:
    cards: List[Dict[str, Any]] = []
    for spec in meta.get("argument_specs", []):
        if not spec.required:
            continue
        cards.append(
            {
                "parameter": spec.property_name,
                "display_name": spec.preferred_option or spec.property_name,
                "description": spec.help_text,
            }
        )

    required_one_of = meta.get("required_one_of", [])
    for group in required_one_of:
        if not group:
            continue
        cards.append(
            {
                "parameter_group": list(group),
                "display_name": " / ".join(group),
                "description": "One of these parameter groups must be provided together.",
            }
        )
    return cards

def _dedupe_text_values(values: Sequence[Any], *, limit: int = 6) -> List[str]:
    deduped: List[str] = []
    seen: set[str] = set()
    for value in values:
        text = str(value or "").strip()
        if not text or text in seen:
            continue
        deduped.append(text)
        seen.add(text)
        if len(deduped) >= limit:
            break
    return deduped

def _guidance_checklist_index(map_payload: Dict[str, Any]) -> Dict[str, Dict[str, Any]]:
    return {
        str(item.get("id")): item
        for item in map_payload.get("workflow_checklist", [])
        if isinstance(item, dict) and item.get("id")
    }

def _checklist_item_paths_for_guidance(item: Dict[str, Any], *, limit: int = 4) -> List[str]:
    for field in ("evidence_display_paths", "evidence_paths", "raw_evidence_paths"):
        value = item.get(field)
        if isinstance(value, list) and value:
            return _dedupe_text_values(value, limit=limit)
    return []

def _candidate_from_checklist_item(
    checklist_index: Dict[str, Dict[str, Any]],
    item_id: str,
    *,
    label: str,
    why_it_matches: str,
    limit: int = 4,
) -> Optional[Dict[str, Any]]:
    item = checklist_index.get(item_id, {})
    if not isinstance(item, dict):
        return None
    paths = _checklist_item_paths_for_guidance(item, limit=limit)
    if not paths:
        return None
    return {
        "source_id": item_id,
        "source_label": str(item.get("label") or item.get("label_zh") or item_id),
        "label": label,
        "why_it_matches": why_it_matches,
        "paths": paths,
    }

def _cluster_features_indexing_note(command_name: str) -> str:
    label = "tme_cluster" if command_name == "tme_cluster" else "nmf"
    return (
        f"For `{label}`, the first column is the sample ID and is excluded before counting `--features`, "
        "so a range such as `1:22` refers to the second through twenty-third actual CSV columns. The left bound is commonly `1`."
    )

def _candidate_from_paths(
    *,
    source_id: str,
    source_label: str,
    label: str,
    why_it_matches: str,
    paths: Sequence[Any],
    preferred: bool = False,
    needs_user_choice: bool = False,
    selection_guidance: str = "",
    features_indexing_note: str = "",
    suggested_id_column: str = "",
    limit: int = 4,
) -> Optional[Dict[str, Any]]:
    deduped_paths = _dedupe_text_values(paths, limit=limit)
    if not deduped_paths:
        return None
    candidate: Dict[str, Any] = {
        "source_id": source_id,
        "source_label": source_label,
        "label": label,
        "why_it_matches": why_it_matches,
        "paths": deduped_paths,
    }
    if preferred:
        candidate["preferred"] = True
    if needs_user_choice:
        candidate["needs_user_choice"] = True
    if selection_guidance:
        candidate["selection_guidance"] = selection_guidance
    if features_indexing_note:
        candidate["features_indexing_note"] = features_indexing_note
    if suggested_id_column:
        candidate["suggested_id_column"] = suggested_id_column
    return candidate

def _cluster_deconvolution_input_candidates(command_name: str, map_payload: Dict[str, Any]) -> List[Dict[str, Any]]:
    methods = map_payload.get("deconvolution_methods", {})
    if not isinstance(methods, dict):
        return []
    evidence = methods.get("evidence", {})
    if not isinstance(evidence, dict):
        return []

    candidates: List[Dict[str, Any]] = []
    for spec in _host.CLUSTER_DECONVOLUTION_INPUT_PREFERENCES:
        paths = evidence.get(spec["id"])
        if not isinstance(paths, list) or not paths:
            continue
        candidate = _candidate_from_paths(
            source_id=f"deconvolution:{spec['id']}",
            source_label=spec["label"],
            label=f"Detected {spec['label']}",
            why_it_matches=spec["why"],
            paths=paths,
            preferred=not candidates,
            selection_guidance=(
                "This is usually easier to execute directly than a very wide signature-score matrix."
            ),
            features_indexing_note=_cluster_features_indexing_note(command_name),
            suggested_id_column="ID",
        )
        if candidate:
            candidates.append(candidate)
    return candidates

def _cluster_signature_input_candidate(command_name: str, checklist_index: Dict[str, Dict[str, Any]]) -> Optional[Dict[str, Any]]:
    item = checklist_index.get("feature_scoring", {})
    if not isinstance(item, dict):
        return None
    return _candidate_from_paths(
        source_id="feature_scoring",
        source_label=str(item.get("label") or item.get("label_zh") or "feature_scoring"),
        label="Detected signature-score outputs",
        why_it_matches=(
            "These signature-score outputs can be clustered, but they should usually be used only after the user confirms which signature subset is biologically meaningful."
        ),
        paths=_checklist_item_paths_for_guidance(item, limit=4),
        needs_user_choice=True,
        selection_guidance=(
            "Do not auto-run clustering on the whole signature matrix when it may contain many hundreds or thousands of columns. Ask the user which signature subset or family they want to cluster on first."
        ),
        features_indexing_note=_cluster_features_indexing_note(command_name),
    )

def _command_existing_input_candidates(command_name: str, map_payload: Dict[str, Any]) -> List[Dict[str, Any]]:
    checklist_index = _guidance_checklist_index(map_payload)
    candidates: List[Dict[str, Any]] = []

    def add(item_id: str, label: str, why_it_matches: str, **extras: Any) -> None:
        candidate = _candidate_from_checklist_item(
            checklist_index,
            item_id,
            label=label,
            why_it_matches=why_it_matches,
        )
        if candidate:
            if extras:
                candidate.update(extras)
            candidates.append(candidate)

    if command_name in _host.FULL_PIPELINE_COMMANDS | _host.RAW_FASTQ_STAGE_COMMANDS | _host.REPERTOIRE_COMMANDS:
        add(
            "raw_data",
            "Detected raw sequencing inputs",
            "These detected raw sequencing files are the natural starting point for a fresh upstream or end-to-end run.",
        )

    if command_name in {"runall", "batch_salmon", "batch_star_count", "trust4"}:
        add(
            "quality_control",
            "Detected cleaned FASTQ outputs",
            "If cleaned FASTQ outputs already exist, they may be the practical sequencing handoff for the next upstream step.",
        )

    if command_name == "merge_salmon":
        add(
            "salmon_quant_merge",
            "Detected Salmon quantification outputs",
            "These detected Salmon quantification outputs are the direct merge inputs for merge_salmon.",
        )

    if command_name == "prepare_salmon":
        add(
            "salmon_quant_merge",
            "Detected merged Salmon outputs",
            "These merged Salmon outputs are the most likely direct inputs for prepare_salmon before downstream TPM use.",
        )

    if command_name in {
        "calculate_sig_score",
        "cibersort",
        "quantiseq",
        "epic",
        "mcpcounter",
        "estimate",
        "IPS",
        "LR_cal",
        "bayesprism",
        "tme_profile",
    } | _host.MATRIX_PREPARATION_COMMANDS:
        add(
            "tpm_matrix_ready",
            "Detected TPM-like matrix candidates",
            "These are the most likely bulk-expression inputs that can feed this downstream command directly.",
        )

    if command_name in {"tme_cluster", "nmf"}:
        candidates.extend(_cluster_deconvolution_input_candidates(command_name, map_payload))
        add(
            "immune_deconvolution",
            "Detected deconvolution result directories",
            "These detected deconvolution directories are valid clustering inputs, and they should usually be preferred before a very wide signature-score matrix.",
        )
        signature_candidate = _cluster_signature_input_candidate(command_name, checklist_index)
        if signature_candidate:
            candidates.append(signature_candidate)
        add(
            "tpm_matrix_ready",
            "Detected TPM-like matrix fallback inputs",
            "If you want to rebuild or curate the feature matrix first, these TPM-like inputs are the upstream fallback starting point.",
        )

    if command_name == "merge_star_count":
        add(
            "star_quant_merge",
            "Detected STAR result directories",
            "These directories already contain STAR-side outputs that can be merged into a cohort-level count matrix.",
        )

    if command_name == "count2tpm":
        add(
            "star_quant_merge",
            "Detected merged STAR counts",
            "These STAR-side outputs are the most likely direct inputs for count2tpm before downstream TPM analysis.",
        )

    if command_name in _host.HLA_COMMANDS:
        add(
            "raw_data",
            "Detected upstream sequencing inputs",
            "These paths show the dataset origin, but HLA commands still need the right BAM/CRAM or paired-FASTQ handoff depending on the chosen workflow.",
        )
        add(
            "hla_typing_summary",
            "Detected HLA result outputs",
            "These existing HLA outputs help decide whether to interpret current results or rerun the native HLA workflow.",
        )

    if command_name in _host.REPERTOIRE_COMMANDS:
        add(
            "tcr_bcr_summary",
            "Detected repertoire-analysis outputs",
            "These existing repertoire outputs help decide whether to reuse current results or rerun native TRUST4.",
        )

    if command_name == "LR_cal":
        add(
            "ligand_receptor_analysis",
            "Detected ligand-receptor outputs",
            "These existing LR_cal-style outputs help decide whether to interpret current results or rerun ligand-receptor scoring.",
        )

    if command_name in {"tme_profile"} | _host.DECONVOLUTION_METHOD_COMMANDS:
        add(
            "immune_deconvolution",
            "Detected deconvolution output directories",
            "These existing downstream TME outputs indicate that part of the bundle may already exist and should be reused or summarized before rerunning.",
        )

    return candidates[:6]

def _first_existing_path(candidates: Sequence[Path]) -> Optional[Path]:
    for candidate in candidates:
        try:
            if candidate.exists():
                return candidate
        except OSError:
            continue
    return None

def _find_stage_dir(root: Path, names: Sequence[str]) -> Optional[Path]:
    return _first_existing_path([root / name for name in names])

def _find_first_matching_file(search_roots: Sequence[Path], patterns: Sequence[str]) -> Optional[Path]:
    for search_root in search_roots:
        try:
            if not search_root.exists() or not search_root.is_dir():
                continue
        except OSError:
            continue
        for pattern in patterns:
            try:
                for match in sorted(search_root.glob(pattern)):
                    if match.is_file():
                        return match
            except OSError:
                continue
    return None

def _guess_project_name_from_path(path: Optional[Path]) -> str:
    if path is None:
        return "project"
    name = path.name
    for suffix in (
        "_merged_salmon_tpm.tsv.gz",
        "_merged_salmon_tpm.tsv",
        "_salmon_tpm.tsv.gz",
        "_salmon_tpm.tsv",
        "_tpm_gene_symbols.tsv.gz",
        "_tpm_gene_symbols.tsv",
        ".STAR.count.tsv.gz",
        ".STAR.count.tsv",
        ".csv.gz",
        ".tsv.gz",
        ".csv",
        ".tsv",
    ):
        if name.endswith(suffix):
            trimmed = name[: -len(suffix)].strip("_-.")
            if trimmed:
                return trimmed
    stem = path.stem.strip("_-.")
    return stem or path.parent.name or "project"

def _standardized_tpm_paths(project_root: Path) -> Dict[str, Path]:
    tpm_dir = project_root / "03-tpm"
    return {
        "dir": tpm_dir,
        "salmon_intermediate": tpm_dir / "prepare_salmon.csv",
        "star_intermediate": tpm_dir / "count2tpm.csv",
        "standardized_tpm": tpm_dir / "tpm_matrix.csv",
    }

def _build_target_retry_arguments(
    command_name: str,
    standardized_tpm_path: Path,
    original_arguments: Optional[Dict[str, Any]] = None,
) -> Optional[Dict[str, Any]]:
    if command_name not in _host.DOWNSTREAM_MATRIX_COMMANDS:
        return None
    if original_arguments:
        retry_args = dict(original_arguments)
        retry_args["input"] = str(standardized_tpm_path)
        return retry_args
    return {"input": str(standardized_tpm_path)}

def _downstream_recovery_paths_from_project_root(
    command_name: str,
    project_root: Optional[Path],
    *,
    original_arguments: Optional[Dict[str, Any]] = None,
) -> List[Dict[str, Any]]:
    if command_name not in _host.DOWNSTREAM_MATRIX_COMMANDS or project_root is None:
        return []
    try:
        if not project_root.exists() or not project_root.is_dir():
            return []
    except OSError:
        return []

    tpm_paths = _standardized_tpm_paths(project_root)
    salmon_dir = _find_stage_dir(project_root, _host.SALMON_STAGE_DIR_NAMES)
    star_dir = _find_stage_dir(project_root, _host.STAR_STAGE_DIR_NAMES)
    salmon_search_roots = [project_root]
    if salmon_dir is not None:
        salmon_search_roots.append(salmon_dir)
    star_search_roots = [project_root]
    if star_dir is not None:
        star_search_roots.append(star_dir)

    salmon_merged_matrix = _find_first_matching_file(
        salmon_search_roots,
        (
            "*_merged_salmon_tpm.tsv.gz",
            "*_merged_salmon_tpm.tsv",
            "*_salmon_tpm.tsv.gz",
            "*_salmon_tpm.tsv",
        ),
    )
    star_merged_matrix = _find_first_matching_file(
        star_search_roots,
        (
            "*.STAR.count.tsv.gz",
            "*.STAR.count.tsv",
            "*_merged_star_count.tsv.gz",
            "*_merged_star_count.tsv",
        ),
    )

    recovery_paths: List[Dict[str, Any]] = []
    target_retry_arguments = _build_target_retry_arguments(
        command_name,
        tpm_paths["standardized_tpm"],
        original_arguments=original_arguments,
    )

    if salmon_merged_matrix is not None or salmon_dir is not None:
        project_name = _guess_project_name_from_path(salmon_merged_matrix or salmon_dir)
        salmon_steps: List[Dict[str, Any]] = []
        detected_paths: List[str] = []
        if salmon_merged_matrix is not None:
            detected_paths.append(str(salmon_merged_matrix))
        elif salmon_dir is not None:
            detected_paths.append(str(salmon_dir))

        if salmon_merged_matrix is None and salmon_dir is not None:
            inferred_merged = salmon_dir / f"{project_name}_merged_salmon_tpm.tsv.gz"
            salmon_steps.append(
                {
                    "command": "merge_salmon",
                    "why": "The current downstream matrix looks unusable, so first rebuild the merged Salmon TPM table from existing Salmon quantification outputs.",
                    "suggested_arguments": {
                        "path_salmon": str(salmon_dir),
                        "project": project_name,
                    },
                    "expected_output": str(inferred_merged),
                }
            )
            salmon_merged_matrix = inferred_merged

        if salmon_merged_matrix is not None:
            salmon_steps.append(
                {
                    "command": "prepare_salmon",
                    "why": "Regenerate a clean TPM matrix from the merged Salmon table using IOBRpy's standard Salmon-to-TPM path.",
                    "suggested_arguments": {
                        "input": str(salmon_merged_matrix),
                        "output": str(tpm_paths["salmon_intermediate"]),
                        "return_feature": "symbol",
                        "remove_version": True,
                    },
                    "expected_output": str(tpm_paths["salmon_intermediate"]),
                }
            )
            salmon_steps.append(
                {
                    "command": "log2_eset",
                    "why": "Standardize the regenerated TPM with log2(x+1), because downstream IOBRpy functions should consume the log2_eset output rather than the raw regenerated TPM.",
                    "suggested_arguments": {
                        "input": str(tpm_paths["salmon_intermediate"]),
                        "output": str(tpm_paths["standardized_tpm"]),
                    },
                    "expected_output": str(tpm_paths["standardized_tpm"]),
                }
            )
            retry_step: Dict[str, Any] = {
                "command": command_name,
                "why": "Retry the downstream command on the standardized log2_eset TPM output instead of the failing current matrix.",
            }
            if target_retry_arguments:
                retry_step["suggested_arguments"] = target_retry_arguments
            salmon_steps.append(retry_step)
            recovery_paths.append(
                {
                    "id": f"{command_name}:salmon_regeneration",
                    "title": f"Rebuild standardized TPM from Salmon outputs, then retry {command_name}",
                    "preferred": True,
                    "why_this_path_exists": (
                        "Existing Salmon outputs were detected, so the safest rollback path is to regenerate TPM through prepare_salmon and then standardize it with log2_eset before retrying the downstream command."
                    ),
                    "detected_upstream_paths": detected_paths,
                    "standardized_tpm_output": str(tpm_paths["standardized_tpm"]),
                    "steps": salmon_steps,
                }
            )

    if star_merged_matrix is not None or star_dir is not None:
        project_name = _guess_project_name_from_path(star_merged_matrix or star_dir)
        star_steps: List[Dict[str, Any]] = []
        detected_paths: List[str] = []
        if star_merged_matrix is not None:
            detected_paths.append(str(star_merged_matrix))
        elif star_dir is not None:
            detected_paths.append(str(star_dir))

        if star_merged_matrix is None and star_dir is not None:
            inferred_merged = star_dir / f"{project_name}.STAR.count.tsv.gz"
            star_steps.append(
                {
                    "command": "merge_star_count",
                    "why": "The current downstream matrix looks unusable, so first merge the existing STAR outputs into one cohort count matrix.",
                    "suggested_arguments": {
                        "path": str(star_dir),
                        "project": project_name,
                    },
                    "expected_output": str(inferred_merged),
                }
            )
            star_merged_matrix = inferred_merged

        if star_merged_matrix is not None:
            star_steps.append(
                {
                    "command": "count2tpm",
                    "why": "Convert the merged STAR count matrix back into TPM before retrying the downstream command.",
                    "suggested_arguments": {
                        "input": str(star_merged_matrix),
                        "output": str(tpm_paths["star_intermediate"]),
                        "idtype": "ensembl",
                        "org": "hsa",
                        "remove_version": True,
                    },
                    "expected_output": str(tpm_paths["star_intermediate"]),
                }
            )
            star_steps.append(
                {
                    "command": "log2_eset",
                    "why": "Standardize the regenerated TPM with log2(x+1), because downstream IOBRpy functions should consume the log2_eset output rather than the raw regenerated TPM.",
                    "suggested_arguments": {
                        "input": str(tpm_paths["star_intermediate"]),
                        "output": str(tpm_paths["standardized_tpm"]),
                    },
                    "expected_output": str(tpm_paths["standardized_tpm"]),
                }
            )
            retry_step = {
                "command": command_name,
                "why": "Retry the downstream command on the standardized log2_eset TPM output instead of the failing current matrix.",
            }
            if target_retry_arguments:
                retry_step["suggested_arguments"] = target_retry_arguments
            star_steps.append(retry_step)
            recovery_paths.append(
                {
                    "id": f"{command_name}:star_regeneration",
                    "title": f"Rebuild standardized TPM from STAR outputs, then retry {command_name}",
                    "preferred": salmon_merged_matrix is None and salmon_dir is None,
                    "why_this_path_exists": (
                        "Existing STAR outputs were detected, so IOBRpy can roll back through count merging and TPM regeneration, then standardize the new TPM with log2_eset before retrying the downstream command."
                    ),
                    "detected_upstream_paths": detected_paths,
                    "standardized_tpm_output": str(tpm_paths["standardized_tpm"]),
                    "steps": star_steps,
                }
            )

    return recovery_paths

def _project_root_from_map_payload(map_payload: Dict[str, Any]) -> Optional[Path]:
    path_value = map_payload.get("path")
    if not isinstance(path_value, str) or not path_value:
        return None
    candidate = Path(path_value)
    if candidate.is_dir():
        return candidate
    return candidate.parent if candidate.parent else None

def _pathlike_argument_paths(arguments: Dict[str, Any]) -> List[Path]:
    paths: List[Path] = []
    pathish_keys = {
        "input",
        "output",
        "path",
        "path_salmon",
        "fastq",
        "fqdir",
        "bam",
        "bam_dir",
        "read1",
        "read2",
        "sc_dat",
        "cell_state_labels",
        "cell_type_labels",
    }
    for key, value in arguments.items():
        if key not in pathish_keys:
            continue
        values = value if isinstance(value, list) else [value]
        for item in values:
            if not isinstance(item, str) or not item:
                continue
            paths.append(Path(item))
    return paths

def _score_pipeline_root_candidate(candidate: Path) -> int:
    score = 0
    try:
        if not candidate.exists() or not candidate.is_dir():
            return score
    except OSError:
        return score
    for marker in _host.PIPELINE_ROOT_MARKERS:
        try:
            if (candidate / marker).exists():
                score += 3
        except OSError:
            continue
    try:
        if any(candidate.glob("*_merged_salmon_tpm.tsv*")):
            score += 4
        if any(candidate.glob("*.STAR.count.tsv*")):
            score += 4
        if any(candidate.glob("*tpm*.tsv*")) or any(candidate.glob("*tpm*.csv*")):
            score += 2
    except OSError:
        return score
    return score

def _guess_project_root_from_arguments(arguments: Dict[str, Any]) -> Optional[Path]:
    best_candidate: Optional[Path] = None
    best_score = -1
    for argument_path in _pathlike_argument_paths(arguments):
        start = argument_path if argument_path.is_dir() else argument_path.parent
        lineage = [start, *list(start.parents)[:6]]
        for candidate in lineage:
            score = _score_pipeline_root_candidate(candidate)
            if score > best_score:
                best_candidate = candidate
                best_score = score
    if best_candidate is not None and best_score > 0:
        return best_candidate
    fallback_paths = _pathlike_argument_paths(arguments)
    if fallback_paths:
        fallback = fallback_paths[0]
        return fallback if fallback.is_dir() else fallback.parent
    return None

def _native_failure_classification(command_name: str, stdout: str, stderr: str) -> Dict[str, Any]:
    combined = f"{stdout}\n{stderr}".lower()
    if "cannot save file into a non-existent directory" in combined:
        return {
            "id": "missing_output_directory",
            "summary": "The command failed because the parent output directory does not exist yet.",
            "retryable": True,
        }
    if command_name == "bayesprism":
        if "gene names of reference and mixture do not match" in combined:
            return {
                "id": "bayesprism_gene_name_mismatch",
                "summary": "BayesPrism rejected the current matrix because its gene names do not match the reference gene space closely enough.",
                "retryable": True,
            }
        if "zero-size array to reduction operation maximum" in combined or "a total of 0 gene" in combined:
            return {
                "id": "bayesprism_empty_or_filtered_matrix",
                "summary": "BayesPrism ended up with an effectively unusable mixture matrix after preprocessing and filtering.",
                "retryable": True,
            }
    if command_name in _host.DOWNSTREAM_MATRIX_COMMANDS and (
        "gene names" in combined
        or "index" in combined
        or "empty" in combined
        or "no identity" in combined
        or "zero-size array" in combined
    ):
        return {
            "id": "downstream_matrix_input_incompatible",
            "summary": "The downstream command appears to have failed on the current matrix representation rather than on a missing executable.",
            "retryable": True,
        }
    return {
        "id": "native_command_failed",
        "summary": "The native command failed and may need parameter review or an upstream input fix.",
        "retryable": False,
    }

def _native_failure_guidance(
    command_name: str,
    arguments: Dict[str, Any],
    stdout: str,
    stderr: str,
) -> Dict[str, Any]:
    classification = _native_failure_classification(command_name, stdout, stderr)
    project_root = _guess_project_root_from_arguments(arguments)
    recovery_paths = _downstream_recovery_paths_from_project_root(
        command_name,
        project_root,
        original_arguments=arguments,
    )
    host_instructions: List[str] = []
    if classification["id"] == "missing_output_directory":
        host_instructions.append("Create the missing parent output directory, then retry the same native command.")
    if recovery_paths:
        host_instructions.append(
            "If the current TPM-like matrix appears unusable, follow the preferred upstream recovery path instead of stopping at the first downstream failure."
        )
        host_instructions.append(
            "When regenerating TPM from Salmon or STAR outputs, run log2_eset on the regenerated TPM before retrying downstream functions."
        )
        host_instructions.append(
            "After an upstream recovery path runs, report the generated_output_paths from auto_recovery so users can see the concrete regenerated files."
        )
    if command_name == "bayesprism":
        host_instructions.append(
            "Do not jump straight to demanding a custom single-cell reference if a standardized TPM regeneration path is still available from existing Salmon or STAR outputs."
        )
    return {
        "classification": classification,
        "project_root_guess": str(project_root) if project_root is not None else None,
        "upstream_recovery_paths": recovery_paths,
        "host_agent_instructions": host_instructions,
    }
