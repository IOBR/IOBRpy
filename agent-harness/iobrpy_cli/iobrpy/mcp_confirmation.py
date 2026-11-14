"""Command reasoning, guardrails and confirmation questions.

Runtime hooks stay on the original module to preserve its public integration API.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

from . import mcp_server as _host


def _command_agent_reasoning_rules(
    command_name: str,
    existing_input_candidates: List[Dict[str, Any]],
) -> List[str]:
    if command_name == "runall":
        return [
            "Prefer `runall` only when the user truly wants the full FASTQ-to-TME workflow from raw sequencing data.",
            "If the scanned path already contains TPM or downstream TME outputs, summarize resume-versus-rerun before recommending a fresh full-pipeline run.",
            "Treat `runall` as a broad wrapper that subsumes QC, quantification, TPM generation, signature scoring, six default TME methods, LR_cal, and TRUST4.",
        ]
    if command_name == "fastq_qc":
        return [
            "Keep `fastq_qc` as the QC-only step when the user wants cleaning or report generation without immediate downstream quantification.",
            "Do not suggest `fastq_qc` as the main next step if the user already has a ready TPM matrix or clearly wants downstream TME analysis.",
        ]
    if command_name in {"batch_salmon", "batch_star_count"}:
        quantifier = "Salmon" if command_name == "batch_salmon" else "STAR"
        return [
            f"Keep `{command_name}` as the quantification-only {quantifier} step when the user wants {quantifier} outputs without the rest of the full pipeline.",
            "Do not silently upgrade a quantification-only request into `runall` unless the user explicitly wants the whole workflow.",
            "If merged matrices already exist, prefer the merge or TPM-conversion step instead of rerunning quantification by default.",
        ]
    if command_name in {"merge_salmon", "merge_star_count"}:
        return [
            f"Use `{command_name}` only after per-sample quantification outputs already exist; it is a merge stage, not a raw-FASTQ entrypoint.",
            "Explain that this step creates a cohort-level matrix but does not by itself finish downstream TPM profiling or TME analysis.",
        ]
    if command_name in {"prepare_salmon", "count2tpm"}:
        return [
            f"Use `{command_name}` as the matrix-conversion step after merged quantification outputs already exist, not as a raw-FASTQ or downstream-TME entrypoint.",
            "If a ready TPM-like matrix already exists in the scanned path, default to reuse or inspection before suggesting a regeneration step.",
            "Identifier handling matters here, so the agent should keep return-feature/idtype/version-stripping choices visible instead of assuming they are irrelevant.",
        ]
    if command_name == "anno_eset":
        return [
            "Treat `anno_eset` as a preprocessing repair step for probe annotation, identifier harmonization, or duplicate-collapsing, not as a default downstream TME stage.",
            "Only mention it when the matrix identifiers or annotation source genuinely need clarification.",
        ]
    if command_name == "mouse2human_eset":
        return [
            "Treat `mouse2human_eset` as an explicit cross-species preprocessing step, not as a default requirement for human matrices.",
            "Only recommend it when the matrix appears to use mouse gene symbols or the user explicitly asks for mouse-to-human conversion.",
        ]
    if command_name == "log2_eset":
        return [
            "Treat `log2_eset` as an explicit matrix-transformation request, not as a default downstream step.",
            "Only recommend it when the user asks for a log-transformed matrix or a downstream task clearly requires that representation.",
        ]
    if command_name == "calculate_sig_score":
        return [
            "Keep `calculate_sig_score` visible when the user wants signatures or pathway scores only, without the rest of the downstream TME bundle.",
            "If the user really wants several downstream methods plus LR_cal, `tme_profile` is usually the broader and more efficient route.",
        ]
    if command_name == "tme_profile":
        return [
            "Prefer `tme_profile` when the user has a TPM-like matrix and wants the standard downstream bundle, not just one method.",
            "Do not suggest `tme_profile` if the user explicitly wants only one downstream method such as CIBERSORT, EPIC, or LR_cal.",
            "Treat it as the TPM-to-TME wrapper, not as a path-parsing or FASTQ-entrypoint command.",
            "If the current TPM-like matrix looks unusable, roll back to existing Salmon or STAR outputs, regenerate TPM, and run log2_eset before retrying downstream analysis.",
        ]
    if command_name in {"cibersort", "quantiseq", "epic", "mcpcounter", "estimate", "IPS"}:
        return [
            f"Keep `{command_name}` visible when the user explicitly wants this method rather than the broader `tme_profile` bundle.",
            "Use a detected TPM-like matrix as input rather than a directory path or raw FASTQ root.",
            "If the user wants several TME methods together, `tme_profile` is usually the cleaner recommendation.",
            "If the current TPM-like matrix fails, prefer regenerating standardized TPM from Salmon or STAR outputs and then applying log2_eset before retrying this downstream method.",
        ]
    if command_name == "LR_cal":
        return [
            "Treat `LR_cal` as the ligand-receptor branch on top of a ready TPM-like matrix, not as a quantification or deconvolution command.",
            "If ligand-receptor outputs already exist, prefer interpretation or explicit rerun reasoning instead of blindly recommending another LR_cal execution.",
            "If the current TPM-like matrix fails, prefer regenerating standardized TPM from Salmon or STAR outputs and then applying log2_eset before retrying LR_cal.",
        ]
    if command_name == "bayesprism":
        return [
            "Treat `bayesprism` as the optional Bayesian deconvolution branch outside the default six-method bundle.",
            "Default to IOBRpy's bundled reference behavior unless the user explicitly wants to override it with a custom single-cell reference.",
            "Use a detected TPM-like matrix as the bulk input and explain that BayesPrism writes its own dedicated output directory.",
            "If the current TPM-like matrix fails, first try regenerating standardized TPM from detected Salmon or STAR outputs and run log2_eset before considering a custom single-cell reference override.",
        ]
    if command_name in _host.CLUSTERING_COMMANDS:
        return [
            "Prefer detected deconvolution matrices before very wide signature-score matrices for clustering-style requests.",
            "Keep `tme_cluster` ahead of `nmf` for ordinary subtype discovery unless the user explicitly asks for factorization-style latent programs.",
        ]
    if command_name == "extract_hla_read":
        return [
            "Use `extract_hla_read` only when the user is starting from sorted and indexed BAM/CRAM files and needs the HLA-read extraction step specifically.",
            "Do not substitute it for `spechla` or `hla_typing` when the user actually wants a direct SpecHLA run or the batch wrapper.",
        ]
    if command_name == "spechla":
        return [
            "Keep `spechla` as the per-sample paired-FASTQ SpecHLA route.",
            "Prefer the batch `hla_typing` wrapper when the user has a BAM directory and wants a cohort-scale HLA workflow.",
        ]
    if command_name == "hla_typing":
        return [
            "Prefer `hla_typing` for batch HLA typing over a BAM directory when the user wants the whole extract-plus-SpecHLA workflow.",
            "Do not collapse it into `spechla` unless the user is clearly working on one sample with paired FASTQ inputs.",
        ]
    if command_name == "trust4":
        return [
            "Treat `trust4` as the native repertoire-reconstruction command for FASTQ, BAM, or directory inputs.",
            "Do not treat external MixCR-style outputs as proof that native TRUST4 has already been run.",
            "When repertoire outputs already exist, explain reuse-versus-rerun instead of recommending a blind native rerun.",
        ]
    return []

def _command_detected_input_story(command_name: str, existing_input_candidates: List[Dict[str, Any]]) -> str:
    if not existing_input_candidates:
        return ""
    if command_name == "runall":
        return (
            "Use detected raw or cleaned FASTQ roots as the real entrypoints for `runall`. If the path already contains substantial downstream outputs, explain reuse-versus-rerun before proposing a fresh full-pipeline run."
        )
    if command_name in _host.RAW_FASTQ_STAGE_COMMANDS:
        return (
            "Use detected raw or cleaned FASTQ roots as the sequencing entrypoint for this upstream step, and keep it separate from full-pipeline reruns unless the user explicitly wants the whole workflow."
        )
    if command_name in {"merge_salmon", "prepare_salmon"}:
        return (
            "Treat the detected Salmon-side outputs below as the direct upstream handoff. These are mid-pipeline matrix-building steps, not raw-FASTQ entrypoints."
        )
    if command_name in {"merge_star_count", "count2tpm"}:
        return (
            "Treat the detected STAR-side outputs below as the direct upstream handoff. These are count merging or TPM-conversion steps rather than full quantification reruns."
        )
    if command_name in _host.MATRIX_PREPARATION_COMMANDS:
        return (
            "The most likely inputs are ready TPM-like matrices. These commands are preprocessing repairs, so they should only be used when annotation, species conversion, or log transformation is actually needed."
        )
    if command_name == "bayesprism":
        return (
            "The most likely bulk input is the detected TPM-like matrix below; BayesPrism can use IOBRpy's bundled reference by default, and a custom single-cell reference is only needed when overriding it."
        )
    if command_name in {"tme_profile"} | _host.DOWNSTREAM_SINGLE_METHOD_COMMANDS:
        return (
            "The most likely direct input is the detected TPM-like matrix below. Use it as the concrete bulk-expression handoff instead of referring vaguely to a directory."
        )
    if command_name in {"tme_cluster", "nmf"}:
        return (
            "Prefer a detected deconvolution matrix first, especially CIBERSORT when it is available. Use signature-score outputs only after the user confirms which subset to cluster on, because those files can be very wide. Remember that `--features` counts only feature columns and excludes the first sample-ID column."
        )
    if command_name in _host.HLA_COMMANDS:
        return (
            "Use the detected sequencing or HLA-result paths below to explain whether the user is resuming from existing HLA outputs or starting a fresh native HLA workflow. The exact required handoff still differs across extract_hla_read, spechla, and hla_typing."
        )
    if command_name in _host.REPERTOIRE_COMMANDS:
        return (
            "Use the detected sequencing or repertoire-result paths below to explain whether TRUST4 should rerun natively or whether existing repertoire outputs should be reused first."
        )
    return "Use the detected inputs below when explaining what this command can run on right now."

def _command_execution_guardrails(
    command_name: str,
    existing_input_candidates: List[Dict[str, Any]],
) -> List[str]:
    if command_name == "runall":
        return [
            "Use `runall` only when the user truly wants the full FASTQ-to-TME workflow from raw sequencing inputs.",
            "Do not default to `runall` if the scanned path already contains reusable TPM or downstream TME outputs; explain resume-versus-rerun first.",
            "Confirm `--mode`, `--index`, `--project`, sequencing layout (`--se` or paired-end), and FASTQ suffix handling before execution.",
            "Create or choose a clean output root instead of pointing `runall` at an existing downstream-results directory.",
        ]
    if command_name == "fastq_qc":
        return [
            "Use `fastq_qc` only when the user wants QC and cleaning specifically, rather than the full quantification pipeline.",
            "Confirm FASTQ pairing or single-end layout and the read suffix pattern before execution.",
            "Create or verify the QC output directory before writing fastp and MultiQC results.",
        ]
    if command_name in {"batch_salmon", "batch_star_count"}:
        quantifier = "Salmon" if command_name == "batch_salmon" else "STAR"
        return [
            f"Keep `{command_name}` as the quantification-only {quantifier} step instead of silently upgrading the request to `runall`.",
            "Confirm the index path, FASTQ pairing or single-end layout, and read suffix handling before execution.",
            "If merged quantification outputs already exist, prefer merge or TPM-conversion steps before rerunning quantification by default.",
        ]
    if command_name in {"merge_salmon", "merge_star_count"}:
        return [
            f"Use `{command_name}` only after per-sample quantification outputs already exist.",
            "Explain that this step produces a cohort-level matrix, not the final downstream TME bundle by itself.",
            "Create or verify the output destination before writing the merged matrix.",
        ]
    if command_name in {"prepare_salmon", "count2tpm"}:
        return [
            f"Use `{command_name}` only after the correct merged upstream matrix has been chosen; do not treat it as a raw-FASTQ command.",
            "If a ready TPM-like matrix already exists, do not regenerate it by default unless the user explicitly wants a clean rerun.",
            "Keep identifier-handling choices visible, because feature space and version stripping can change downstream compatibility.",
        ]
    if command_name == "anno_eset":
        return [
            "Use `anno_eset` only when the matrix identifiers truly need annotation or duplicate collapsing.",
            "Confirm the annotation source and duplicate-resolution method before execution.",
            "Do not substitute `anno_eset` for TPM-conversion commands such as prepare_salmon or count2tpm.",
        ]
    if command_name == "mouse2human_eset":
        return [
            "Use `mouse2human_eset` only when the matrix genuinely uses mouse gene symbols and downstream human-space analysis is intended.",
            "Confirm whether the input is a matrix or a table with a dedicated symbol column before execution.",
            "Do not suggest this step for already-human expression matrices.",
        ]
    if command_name == "log2_eset":
        return [
            "Use `log2_eset` only on a matrix that is not already log-transformed.",
            "Do not auto-apply log2 transformation unless the user explicitly wants it or a downstream task clearly requires it.",
            "Create or verify the output path before writing the transformed matrix.",
        ]
    if command_name == "calculate_sig_score":
        return [
            "Use a TPM-like matrix as input rather than a directory path.",
            "Confirm the signature family or subset and scoring method before execution when the user does not want the full built-in collection.",
            "If the user wants deconvolution or LR_cal too, prefer `tme_profile` instead of a standalone signature-only run.",
        ]
    if command_name == "tme_profile":
        return [
            "Use `tme_profile` only with a concrete TPM-like matrix file, not with a directory path or raw FASTQ root.",
            "Prefer standalone methods when the user explicitly asks for only one downstream output.",
            "Create or verify the output directory before execution, because the bundled workflow writes several downstream subdirectories.",
        ]
    if command_name == "cibersort":
        return [
            "Use a TPM-like matrix as input, not a raw FASTQ directory.",
            "Do not default to this standalone command if the user really wants the broader `tme_profile` bundle.",
            "Change `--QN`, absolute scoring, or related options only when the user intentionally needs those CIBERSORT-specific modes.",
        ]
    if command_name == "mcpcounter":
        return [
            "Use a TPM-like matrix as input and confirm the row-identifier namespace before execution.",
            "Do not substitute MCPcounter for the broader `tme_profile` bundle when the user wants multiple methods together.",
            "Treat MCPcounter outputs as abundance-style scores rather than fractions when explaining results.",
        ]
    if command_name == "estimate":
        return [
            "Use a TPM-like matrix as input and keep platform handling visible when it matters.",
            "Do not default to the standalone command if the user wants the full downstream TME bundle.",
            "Explain that ESTIMATE produces stromal/immune-style scores rather than cell-fraction outputs.",
        ]
    if command_name == "quantiseq":
        return [
            "Use a TPM-like matrix as input and do not silently toggle quanTIseq preprocessing flags without a reason.",
            "Prefer `tme_profile` when the user wants several downstream methods together.",
            "Treat quanTIseq as a deconvolution branch, not as a clustering or signature-scoring command.",
        ]
    if command_name == "epic":
        return [
            "Use a TPM-like matrix as input and keep EPIC reference choice visible when it matters.",
            "Prefer `tme_profile` when the user wants the broader downstream bundle instead of EPIC alone.",
            "Explain that EPIC output depends on the selected reference mode rather than treating all EPIC runs as identical.",
        ]
    if command_name == "IPS":
        return [
            "Use a TPM-like matrix as input and explain that IPS is score-based rather than a fraction-style deconvolution matrix.",
            "Prefer `tme_profile` if the user wants multiple downstream methods, not only IPS.",
        ]
    if command_name == "LR_cal":
        return [
            "Use a TPM-like matrix as input, not a deconvolution matrix or clustering table.",
            "If LR outputs already exist, prefer interpretation or explicit rerun reasoning before launching another LR_cal run.",
            "Keep cancer-type context visible when it materially changes ligand-receptor scoring interpretation.",
        ]
    if command_name == "bayesprism":
        return [
            "Use a TPM-like matrix as the bulk input rather than a directory path.",
            "Default to IOBRpy's bundled reference unless the user explicitly wants to override it with a custom single-cell reference.",
            "Create or verify the dedicated output directory before execution.",
        ]
    if command_name == "tme_cluster":
        return [
            "Prefer `tme_cluster` over `nmf` for ordinary TME subtype or clustering requests unless the user explicitly asks for NMF or latent-factor decomposition.",
            "When a CIBERSORT result matrix is detected, treat it as the default clustering input before MCPcounter or a very wide signature-score matrix.",
            "For `--features`, count columns after excluding the sample-ID column. Tutorial-style ranges often start from `1`, so `1:22` means the second through twenty-third actual CSV columns.",
            "If the only obvious input is a signature-score matrix, ask the user which signature subset to cluster on before execution instead of auto-using all columns.",
            "Create or verify the parent directory of `--output` before execution, because the workflow does not create missing output parents automatically.",
        ]
    if command_name == "nmf":
        return [
            "Keep `nmf` as the factorization-oriented alternative behind `tme_cluster` unless the user explicitly wants NMF or latent-program discovery.",
            "Tutorial-style NMF examples also use CIBERSORT outputs first, with `--features` counted after excluding the sample-ID column.",
            "If the input is a signature-score matrix, ask the user which subset to factorize before execution instead of auto-using an extremely wide matrix.",
            "Create or verify the output directory path before execution.",
        ]
    if command_name == "extract_hla_read":
        return [
            "Use `extract_hla_read` only when the input is a sorted and indexed BAM/CRAM file.",
            "Confirm the reference setting before execution, because extraction behavior depends on the chosen genome context.",
            "Do not substitute this extraction step for a direct SpecHLA run or the batch hla_typing wrapper.",
        ]
    if command_name == "spechla":
        return [
            "Use `spechla` only for a single sample with paired FASTQ inputs.",
            "Confirm whether the run is exon/RNA-style or WGS-style before execution.",
            "Prefer `hla_typing` when the user has a BAM directory and wants the whole batch workflow.",
        ]
    if command_name == "hla_typing":
        return [
            "Use `hla_typing` as the batch BAM-directory wrapper rather than a single-sample FASTQ command.",
            "Do not collapse it into `spechla` or `extract_hla_read` unless the user explicitly wants to control those lower-level steps.",
            "Create or verify the output directory before execution, because the workflow writes extraction outputs, SpecHLA results, and merged summaries.",
        ]
    if command_name == "trust4":
        return [
            "Confirm whether TRUST4 should run from BAM, a BAM directory, paired FASTQ, single-end FASTQ, or a FASTQ directory before execution.",
            "Do not treat external repertoire outputs such as MixCR as proof that native TRUST4 has already been run.",
            "Create or verify the output directory before execution.",
        ]
    return []

def _command_pre_execution_questions(
    command_name: str,
    existing_input_candidates: List[Dict[str, Any]],
) -> List[Dict[str, str]]:
    if command_name == "runall":
        return [
            {
                "id": "confirm_runall_rerun_scope",
                "question": (
                    "Should this be a true fresh full-pipeline rerun from raw FASTQ, or would you rather continue from the existing intermediate results that were already detected?"
                ),
                "why_ask_now": (
                    "runall is expensive and broad, so the agent should not launch it when resume-or-reuse is the real goal."
                ),
                "recommended_default": "Reuse existing intermediate results before any full rerun unless the user explicitly wants a clean restart.",
            },
            {
                "id": "confirm_runall_mode_and_layout",
                "question": (
                    "Which quantification branch should runall use (Salmon or STAR), and are the sequencing files paired-end or single-end with any non-default suffix pattern?"
                ),
                "why_ask_now": (
                    "These choices change the quantification branch and FASTQ matching behavior across the whole pipeline."
                ),
                "recommended_default": "Use the branch and FASTQ layout that match the actual sequencing files instead of guessing.",
            },
        ]
    if command_name == "fastq_qc":
        return [
            {
                "id": "confirm_fastq_layout_for_qc",
                "question": (
                    "Are these FASTQ files paired-end or single-end, and do they use the default read suffix pattern?"
                ),
                "why_ask_now": (
                    "fastq_qc needs the correct sequencing layout and suffix interpretation before cleaning starts."
                ),
                "recommended_default": "Assume paired-end only when the file naming clearly supports it.",
            }
        ]
    if command_name in {"batch_salmon", "batch_star_count"}:
        quantifier = "Salmon" if command_name == "batch_salmon" else "STAR"
        return [
            {
                "id": f"confirm_{command_name}_scope",
                "question": (
                    f"Do you want only the {quantifier} quantification stage, or should I plan for the later merge, TPM, and downstream analysis steps too?"
                ),
                "why_ask_now": (
                    "This distinguishes a quantification-only request from a broader pipeline request."
                ),
                "recommended_default": f"Stay with `{command_name}` only when the user explicitly wants the isolated {quantifier} stage.",
            },
            {
                "id": f"confirm_{command_name}_layout",
                "question": (
                    "Are the sequencing files paired-end or single-end, and do they use a non-default read suffix pattern?"
                ),
                "why_ask_now": (
                    "Quantification commands depend on correct FASTQ pairing and naming."
                ),
                "recommended_default": "Assume the default suffix only when the filenames clearly match it.",
            },
        ]
    if command_name in {"prepare_salmon", "count2tpm"}:
        upstream_label = "merged Salmon matrix" if command_name == "prepare_salmon" else "merged count matrix"
        return [
            {
                "id": f"confirm_{command_name}_input_matrix",
                "question": (
                    f"Which detected {upstream_label} should be used as the direct input for `{command_name}`?"
                ),
                "why_ask_now": (
                    "Matrix-conversion steps should operate on the correct merged upstream table rather than a guessed file."
                ),
                "recommended_default": f"Use the most obvious detected {upstream_label} unless the user points to a different matrix.",
            }
        ]
    if command_name == "anno_eset":
        return [
            {
                "id": "confirm_annotation_source",
                "question": (
                    "Which annotation source or platform should anno_eset use, and how should duplicate probes be collapsed?"
                ),
                "why_ask_now": (
                    "Annotation source and duplicate handling materially change the resulting matrix."
                ),
                "recommended_default": "Do not guess the annotation source if the platform is not obvious from the matrix.",
            }
        ]
    if command_name == "mouse2human_eset":
        return [
            {
                "id": "confirm_mouse2human_mode",
                "question": (
                    "Is the input a matrix or a general table, and which column contains the mouse symbols if it is not a matrix?"
                ),
                "why_ask_now": (
                    "mouse2human_eset changes behavior between matrix mode and table mode."
                ),
                "recommended_default": "Use matrix mode only when the file is clearly a genes-by-samples matrix.",
            }
        ]
    if command_name == "log2_eset":
        return [
            {
                "id": "confirm_log2_needed_now",
                "question": (
                    "Do you explicitly want a log2(x+1) matrix now, or are you trying to continue directly with downstream analysis from the current TPM-like matrix?"
                ),
                "why_ask_now": (
                    "The agent should not apply log transformation by default if the current matrix is already suitable for the next intended step."
                ),
                "recommended_default": "Skip log2_eset unless the user explicitly needs the transformed matrix.",
            }
        ]
    if command_name == "calculate_sig_score":
        return [
            {
                "id": "confirm_signature_family",
                "question": (
                    "Which signature family or subset should be scored, and do you want only signature output or the broader downstream TME workflow?"
                ),
                "why_ask_now": (
                    "Signature scope changes the biological interpretation and whether calculate_sig_score should stay standalone."
                ),
                "recommended_default": "Stay with a narrower signature-only run only when the user explicitly wants scores without the rest of tme_profile.",
            }
        ]
    if command_name == "tme_profile":
        return [
            {
                "id": "confirm_tme_profile_matrix",
                "question": (
                    "Which detected TPM-like matrix should feed tme_profile, and do you want the full downstream bundle rather than only one method?"
                ),
                "why_ask_now": (
                    "tme_profile needs a concrete matrix file and should not be used when the user really wants only one downstream method."
                ),
                "recommended_default": "Use the clearest detected TPM-like matrix when the user wants the standard downstream bundle.",
            }
        ]
    if command_name == "bayesprism":
        return [
            {
                "id": "confirm_bayesprism_reference_mode",
                "question": (
                    "Should BayesPrism use IOBRpy's bundled reference behavior, or do you want to provide a custom single-cell reference?"
                ),
                "why_ask_now": (
                    "Reference mode changes whether BayesPrism stays on the simplest built-in path or becomes a custom-reference run."
                ),
                "recommended_default": "Use the bundled reference path unless the user explicitly wants a custom single-cell reference.",
            }
        ]
    if command_name == "extract_hla_read":
        return [
            {
                "id": "confirm_extract_hla_read_input",
                "question": (
                    "Are you starting from sorted and indexed BAM/CRAM inputs for HLA-read extraction, or are you actually trying to run a later HLA step?"
                ),
                "why_ask_now": (
                    "extract_hla_read is only the BAM-side preparation step and should not be confused with SpecHLA or batch hla_typing."
                ),
                "recommended_default": "Use extract_hla_read only when the user explicitly wants the BAM-to-HLA-read handoff.",
            }
        ]
    if command_name == "spechla":
        return [
            {
                "id": "confirm_spechla_single_sample_inputs",
                "question": (
                    "Are you running SpecHLA for one sample from paired FASTQ inputs, and should it use exon/RNA mode or WGS mode?"
                ),
                "why_ask_now": (
                    "SpecHLA execution changes with sample scope and exon-versus-WGS interpretation."
                ),
                "recommended_default": "Prefer spechla only for single-sample paired FASTQ workflows.",
            }
        ]
    if command_name == "hla_typing":
        return [
            {
                "id": "confirm_hla_typing_batch_scope",
                "question": (
                    "Do you want the batch hla_typing workflow over a BAM directory, or are you only trying to interpret existing HLA outputs?"
                ),
                "why_ask_now": (
                    "The batch wrapper is expensive and should not be launched if the user only wants to inspect existing HLA results."
                ),
                "recommended_default": "Prefer hla_typing only when the user truly wants a native batch rerun from BAM inputs.",
            }
        ]
    if command_name == "trust4":
        return [
            {
                "id": "confirm_trust4_mode",
                "question": (
                    "Should TRUST4 run from BAM, a BAM directory, paired FASTQ, single-end FASTQ, or a FASTQ directory?"
                ),
                "why_ask_now": (
                    "TRUST4 supports multiple input modes, so the agent should not guess the wrong entrypoint."
                ),
                "recommended_default": "Use the input mode that matches the detected or user-specified sequencing assets.",
            }
        ]
    if command_name not in {"tme_cluster", "nmf"}:
        return []

    questions: List[Dict[str, str]] = []
    deconvolution_candidates = [
        item
        for item in existing_input_candidates
        if isinstance(item, dict) and str(item.get("source_id", "")).startswith("deconvolution:")
    ]
    preferred_candidate = next(
        (item for item in deconvolution_candidates if bool(item.get("preferred"))),
        deconvolution_candidates[0] if deconvolution_candidates else None,
    )
    signature_candidate = next(
        (
            item
            for item in existing_input_candidates
            if isinstance(item, dict) and str(item.get("source_id")) == "feature_scoring"
        ),
        None,
    )

    if preferred_candidate:
        preferred_label = str(
            preferred_candidate.get("source_label")
            or preferred_candidate.get("label")
            or "the preferred detected deconvolution matrix"
        )
        other_labels = [
            str(item.get("source_label") or item.get("label") or item.get("source_id") or "another detected matrix")
            for item in deconvolution_candidates
            if item is not preferred_candidate
        ]
        matrix_phrase = preferred_label
        if other_labels:
            matrix_phrase = f"{preferred_label} instead of {', '.join(other_labels[:2])}"
        questions.append(
            {
                "id": f"confirm_{command_name}_input_matrix",
                "question": (
                    f"I detected {preferred_label} as the best current clustering matrix. "
                    f"Should I use {matrix_phrase}, or do you want a different deconvolution or curated signature matrix?"
                ),
                "why_ask_now": (
                    "Matrix choice changes the clustering feature space. The tutorials prefer CIBERSORT first when it is available, and the agent should not silently switch to another matrix without asking."
                ),
                "recommended_default": (
                    f"Use {preferred_label} as the tutorial-style default when the user has no special preference."
                ),
            }
        )

    if signature_candidate:
        questions.append(
            {
                "id": f"confirm_{command_name}_signature_subset",
                "question": (
                    "If you want to cluster on signature-score outputs instead, which signature subset or column family should be used rather than the whole matrix?"
                ),
                "why_ask_now": (
                    "Signature-score files can contain hundreds or thousands of columns, so the agent should not auto-run clustering on the whole matrix."
                ),
                "recommended_default": (
                    "Stay with the preferred detected deconvolution matrix unless the user explicitly wants a curated signature subset."
                ),
            }
        )

    return questions

def _candidate_choice_label(candidate: Dict[str, Any]) -> str:
    label = str(
        candidate.get("source_label")
        or candidate.get("label")
        or candidate.get("source_id")
        or "detected input"
    )
    paths = candidate.get("paths", [])
    if isinstance(paths, list) and paths:
        first_path = str(paths[0])
        basename = Path(first_path.rstrip("/\\")).name
        if basename and basename not in label:
            return f"{label} ({basename})"
    return label

def _numbered_confirmation_option(
    option_id: str,
    *,
    label: str,
    label_zh: str,
    recommended: bool = False,
) -> Dict[str, Any]:
    return {
        "id": option_id,
        "label": label,
        "label_zh": label_zh,
        "recommended": recommended,
    }

def _matrix_choice_options(existing_input_candidates: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    options: List[Dict[str, Any]] = []
    for candidate in existing_input_candidates[:3]:
        if not isinstance(candidate, dict):
            continue
        label = _candidate_choice_label(candidate)
        source_id = str(candidate.get("source_id") or label)
        options.append(
            _numbered_confirmation_option(
                f"use:{source_id}",
                label=f"Use {label}",
                label_zh=f"用 {label}",
                recommended=bool(candidate.get("preferred")),
            )
        )
    options.append(
        _numbered_confirmation_option(
            "specify_other_input",
            label="Use another file I specify",
            label_zh="我来指定其他文件",
        )
    )
    return options[:4]

def _brief_confirmation_prompt(
    command_name: str,
    question: Dict[str, str],
    existing_input_candidates: List[Dict[str, Any]],
) -> Dict[str, Any]:
    question_id = str(question.get("id") or "")
    prompt = {
        "id": question_id,
        "style": "short_free_text",
        "brief_prompt": str(question.get("question") or ""),
        "brief_prompt_zh": str(question.get("question") or ""),
        "numbered_options": [],
        "recommended_default": str(question.get("recommended_default") or ""),
        "avoid_raw_flag_names": True,
    }

    if question_id == "confirm_runall_rerun_scope":
        prompt.update(
            {
                "style": "numbered_options",
                "brief_prompt": "Before we run anything broad, which path do you want?",
                "brief_prompt_zh": "继续前先确认 1 件事：你想走哪条路？",
                "numbered_options": [
                    _numbered_confirmation_option(
                        "reuse_existing_results",
                        label="Reuse existing results first",
                        label_zh="先复用现有结果（推荐）",
                        recommended=True,
                    ),
                    _numbered_confirmation_option(
                        "rerun_current_stage",
                        label="Rerun only the current stage",
                        label_zh="只重跑当前阶段",
                    ),
                    _numbered_confirmation_option(
                        "rerun_full_pipeline",
                        label="Rerun the whole pipeline",
                        label_zh="从头重跑全流程",
                    ),
                ],
            }
        )
    elif question_id in {
        "confirm_fastq_layout_for_qc",
        "confirm_batch_salmon_layout",
        "confirm_batch_star_count_layout",
    }:
        prompt.update(
            {
                "style": "numbered_options",
                "brief_prompt": "How should I treat the sequencing layout?",
                "brief_prompt_zh": "继续前先确认测序布局：",
                "numbered_options": [
                    _numbered_confirmation_option(
                        "paired_end",
                        label="Paired-end",
                        label_zh="双端测序（推荐）",
                        recommended=True,
                    ),
                    _numbered_confirmation_option(
                        "single_end",
                        label="Single-end",
                        label_zh="单端测序",
                    ),
                    _numbered_confirmation_option(
                        "inspect_suffix_first",
                        label="Check filenames first",
                        label_zh="先检查文件名再决定",
                    ),
                ],
            }
        )
    elif question_id in {
        "confirm_prepare_salmon_input_matrix",
        "confirm_count2tpm_input_matrix",
        "confirm_tme_profile_matrix",
        "confirm_tme_cluster_input_matrix",
        "confirm_nmf_input_matrix",
    }:
        prompt.update(
            {
                "style": "numbered_options",
                "brief_prompt": "Which detected matrix should I use?",
                "brief_prompt_zh": "继续前只确认 1 件事：用哪张矩阵？",
                "numbered_options": _matrix_choice_options(existing_input_candidates),
            }
        )
    elif question_id in {"confirm_tme_cluster_signature_subset", "confirm_nmf_signature_subset"}:
        prompt.update(
            {
                "style": "numbered_options",
                "brief_prompt": "If you want the signature-score file instead, which route should I take?",
                "brief_prompt_zh": "如果你想用 signature 文件聚类，请选：",
                "numbered_options": [
                    _numbered_confirmation_option(
                        "stay_with_detected_deconvolution_matrix",
                        label="Stay with the detected deconvolution matrix",
                        label_zh="继续用已检测到的反卷积矩阵（推荐）",
                        recommended=True,
                    ),
                    _numbered_confirmation_option(
                        "specify_signature_subset",
                        label="I will specify the signature subset",
                        label_zh="我来指定 signature 子集",
                    ),
                ],
            }
        )
    elif question_id == "confirm_bayesprism_reference_mode":
        prompt.update(
            {
                "style": "numbered_options",
                "brief_prompt": "How should BayesPrism choose its reference?",
                "brief_prompt_zh": "BayesPrism 这一步只确认 1 件事：参考数据怎么选？",
                "numbered_options": [
                    _numbered_confirmation_option(
                        "use_bundled_reference",
                        label="Use IOBRpy bundled reference",
                        label_zh="用 IOBRpy 内置 reference（推荐）",
                        recommended=True,
                    ),
                    _numbered_confirmation_option(
                        "use_custom_single_cell_reference",
                        label="Use my custom single-cell reference",
                        label_zh="我提供自定义单细胞 reference",
                    ),
                    _numbered_confirmation_option(
                        "skip_bayesprism_for_now",
                        label="Skip BayesPrism for now",
                        label_zh="先跳过 BayesPrism",
                    ),
                ],
            }
        )
    elif question_id == "confirm_log2_needed_now":
        prompt.update(
            {
                "style": "numbered_options",
                "brief_prompt": "Do you want a log2 matrix now?",
                "brief_prompt_zh": "现在要不要先做 log2_eset？",
                "numbered_options": [
                    _numbered_confirmation_option(
                        "run_log2_now",
                        label="Yes, generate the log2 matrix now",
                        label_zh="要，现在就生成 log2 矩阵",
                    ),
                    _numbered_confirmation_option(
                        "continue_downstream_without_log2_now",
                        label="No, continue downstream first",
                        label_zh="先不做，继续后续分析（推荐）",
                        recommended=True,
                    ),
                ],
            }
        )
    elif question_id == "confirm_hla_typing_batch_scope":
        prompt.update(
            {
                "style": "numbered_options",
                "brief_prompt": "What do you want from HLA typing?",
                "brief_prompt_zh": "HLA 这一步你更想做哪种？",
                "numbered_options": [
                    _numbered_confirmation_option(
                        "run_batch_hla_typing",
                        label="Run the batch HLA workflow",
                        label_zh="跑批量 HLA 分型流程",
                    ),
                    _numbered_confirmation_option(
                        "inspect_existing_hla_results",
                        label="Only inspect existing HLA results",
                        label_zh="只看现有 HLA 结果（推荐）",
                        recommended=True,
                    ),
                ],
            }
        )
    elif question_id == "confirm_extract_hla_read_input":
        prompt.update(
            {
                "style": "numbered_options",
                "brief_prompt": "Which HLA route do you mean?",
                "brief_prompt_zh": "你现在想走哪条 HLA 路线？",
                "numbered_options": [
                    _numbered_confirmation_option(
                        "extract_from_bam",
                        label="Extract HLA reads from BAM/CRAM",
                        label_zh="先从 BAM/CRAM 提取 HLA reads",
                    ),
                    _numbered_confirmation_option(
                        "run_later_hla_step",
                        label="I actually want the later HLA step",
                        label_zh="我其实是想跑后面的 HLA 步骤",
                    ),
                ],
            }
        )
    elif question_id == "confirm_spechla_single_sample_inputs":
        prompt.update(
            {
                "style": "numbered_options",
                "brief_prompt": "How should I run SpecHLA?",
                "brief_prompt_zh": "SpecHLA 这一步怎么跑？",
                "numbered_options": [
                    _numbered_confirmation_option(
                        "paired_fastq_exon_rna",
                        label="Single sample paired FASTQ in exon/RNA mode",
                        label_zh="单样本双端 FASTQ，exon/RNA 模式",
                        recommended=True,
                    ),
                    _numbered_confirmation_option(
                        "paired_fastq_wgs",
                        label="Single sample paired FASTQ in WGS mode",
                        label_zh="单样本双端 FASTQ，WGS 模式",
                    ),
                ],
            }
        )
    elif question_id == "confirm_trust4_mode":
        prompt.update(
            {
                "style": "numbered_options",
                "brief_prompt": "Which TRUST4 input mode should I use?",
                "brief_prompt_zh": "TRUST4 用哪种输入模式？",
                "numbered_options": [
                    _numbered_confirmation_option(
                        "bam_directory",
                        label="BAM directory",
                        label_zh="BAM 目录",
                    ),
                    _numbered_confirmation_option(
                        "paired_fastq",
                        label="Paired FASTQ",
                        label_zh="双端 FASTQ",
                        recommended=True,
                    ),
                    _numbered_confirmation_option(
                        "single_fastq",
                        label="Single-end FASTQ",
                        label_zh="单端 FASTQ",
                    ),
                    _numbered_confirmation_option(
                        "fastq_directory",
                        label="FASTQ directory",
                        label_zh="FASTQ 目录",
                    ),
                ],
            }
        )
    elif question_id == "confirm_signature_family":
        prompt.update(
            {
                "style": "numbered_options",
                "brief_prompt": "What do you want from signature scoring?",
                "brief_prompt_zh": "特征评分这一步你想怎么做？",
                "numbered_options": [
                    _numbered_confirmation_option(
                        "signature_only",
                        label="Only generate signature scores",
                        label_zh="只生成特征评分",
                    ),
                    _numbered_confirmation_option(
                        "full_tme_bundle",
                        label="Run the full downstream TME bundle instead",
                        label_zh="改为跑完整 TME 下游流程",
                        recommended=True,
                    ),
                ],
            }
        )

    return prompt

def _parameter_confirmation_prompt(parameter: Dict[str, Any]) -> Dict[str, Any]:
    parameter_name = str(parameter.get("parameter") or parameter.get("display_name") or "parameter")
    display_name = str(parameter.get("display_name") or parameter_name)
    description = str(parameter.get("description") or "")
    return {
        "id": f"confirm_parameter:{parameter_name}",
        "style": "short_free_text",
        "brief_prompt": f"Before execution, please confirm {display_name}.",
        "brief_prompt_zh": f"执行前再确认一下：{display_name}。",
        "numbered_options": [],
        "recommended_default": description,
        "avoid_raw_flag_names": False,
    }

def _resource_confirmation_prompt(parameter: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    parameter_name = str(parameter.get("parameter") or "").strip()
    if not _host._is_resource_sensitive_parameter(parameter_name):
        return None
    display_name = str(parameter.get("display_name") or parameter_name)
    return {
        "id": f"confirm_resource:{parameter_name}",
        "style": "numbered_options",
        "brief_prompt": (
            f"{display_name} controls runtime and resource use. First inspect CPU cores, load, and free "
            "memory on the execution host, then choose a sensible value instead of blindly using the default."
        ),
        "brief_prompt_zh": "执行前先看运行机器的 CPU/内存占用，再确认线程或并行数；不要直接套默认值。",
        "numbered_options": [
            _numbered_confirmation_option(
                "probe_then_recommend",
                label="Check resources, then recommend a value",
                label_zh="先查资源，再建议数值（推荐）",
                recommended=True,
            ),
            _numbered_confirmation_option(
                "use_conservative_default",
                label="Use a conservative default",
                label_zh="用保守默认值",
            ),
            _numbered_confirmation_option(
                "user_will_specify",
                label="I will specify the value",
                label_zh="我来指定数值",
            ),
        ],
        "recommended_default": "Probe CPU cores, current load, and free memory on the same host before execution.",
        "avoid_raw_flag_names": True,
        "resource_probe_recommended": True,
        "resource_probe_scope": "execution_host",
        "resource_probe_commands": list(_host.RESOURCE_PROBE_COMMANDS),
    }

def _command_concise_confirmation_prompts(
    command_name: str,
    existing_input_candidates: List[Dict[str, Any]],
    confirm_parameters: List[Dict[str, Any]],
    important_optional_parameters: List[Dict[str, Any]],
    pre_execution_questions: List[Dict[str, str]],
) -> List[Dict[str, Any]]:
    prompts: List[Dict[str, Any]] = []
    seen_ids: set[str] = set()

    def add_prompt(prompt: Dict[str, Any]) -> None:
        prompt_id = str(prompt.get("id") or "")
        if prompt_id and prompt_id not in seen_ids:
            prompts.append(prompt)
            seen_ids.add(prompt_id)

    pre_prompts = [
        _brief_confirmation_prompt(command_name, question, existing_input_candidates)
        for question in pre_execution_questions
    ]
    resource_prompts: List[Dict[str, Any]] = []
    resource_seen: set[str] = set()
    for parameter in [*confirm_parameters, *important_optional_parameters]:
        if not isinstance(parameter, dict):
            continue
        prompt = _resource_confirmation_prompt(parameter)
        if not prompt:
            continue
        prompt_id = str(prompt.get("id") or "")
        if prompt_id and prompt_id not in resource_seen:
            resource_prompts.append(prompt)
            resource_seen.add(prompt_id)

    if pre_prompts:
        add_prompt(pre_prompts[0])
        if resource_prompts:
            add_prompt(resource_prompts[0])
        for prompt in pre_prompts[1:]:
            add_prompt(prompt)
    else:
        for prompt in resource_prompts:
            add_prompt(prompt)

    if not prompts:
        for parameter in confirm_parameters[:2]:
            if not isinstance(parameter, dict):
                continue
            prompt = _parameter_confirmation_prompt(parameter)
            add_prompt(prompt)

    return prompts

def _command_guidance_card(
    command_name: str,
    *,
    map_payload: Optional[Dict[str, Any]] = None,
    reason: str,
    category: str,
    priority: int,
    mention_only_if_needed: bool = False,
    relevance_trigger: Optional[str] = None,
) -> Dict[str, Any]:
    meta = _host.get_command_metadata(command_name)
    profile = _host._command_profile(command_name)
    effective_map_payload = map_payload or {}
    existing_input_candidates = _host._command_existing_input_candidates(command_name, effective_map_payload)
    confirm_parameters = list(meta.get("confirm_parameters", []))
    important_optional_parameters = list(meta.get("important_optional_parameters", []))
    pre_execution_questions = _command_pre_execution_questions(command_name, existing_input_candidates)
    upstream_recovery_paths = _host._downstream_recovery_paths_from_project_root(
        command_name,
        _host._project_root_from_map_payload(effective_map_payload),
    )
    return {
        "command": command_name,
        "category": category,
        "priority": priority,
        "summary": meta.get("summary", ""),
        "why_recommended": reason,
        "required_inputs": _host._required_parameter_cards(meta),
        "input_expectations": list(meta.get("input_expectations", [])),
        "expected_outputs": list(meta.get("outputs", [])),
        "confirm_parameters": confirm_parameters,
        "important_optional_parameters": important_optional_parameters,
        "project_context_notes": list(profile.get("project_context_notes", [])),
        "existing_input_candidates": existing_input_candidates,
        "upstream_recovery_paths": upstream_recovery_paths,
        "detected_input_story": _command_detected_input_story(command_name, existing_input_candidates),
        "agent_reasoning_rules": _command_agent_reasoning_rules(command_name, existing_input_candidates),
        "execution_guardrails": _command_execution_guardrails(command_name, existing_input_candidates),
        "pre_execution_questions": pre_execution_questions,
        "concise_confirmation_prompts": _command_concise_confirmation_prompts(
            command_name,
            existing_input_candidates,
            confirm_parameters,
            important_optional_parameters,
            pre_execution_questions,
        ),
        "mention_only_if_needed": mention_only_if_needed,
        "relevance_trigger": relevance_trigger,
    }
