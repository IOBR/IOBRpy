"""Protocol, workflow and command-selection definitions.

Runtime hooks stay on the original module to preserve its public integration API.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

from . import mcp_server as _host


SERVER_INFO = {
    "name": "iobrpy-cli-mcp",
    "title": "iobrpy-cli MCP",
    "version": _host.__version__,
    "description": "Expose native iobrpy commands as MCP tools.",
}

CAPABILITIES = {"tools": {"listChanged": False}}

EXCLUDED_COMMANDS = {"ai"}

FORWARDED_PARSER_RELATIVE_PATHS = {
    "runall": Path("workflow") / "runall.py",
    "tme_profile": Path("workflow") / "tme_profile.py",
    "trust4": Path("workflow") / "trust4.py",
    "extract_hla_read": Path("SpecHLA") / "extract_hla_read.py",
    "hla_typing": Path("workflow") / "hla_typing.py",
}

COMMAND_SEMANTIC_NOTES: Dict[str, Dict[str, List[str]]] = {
    "runall": {
        "default_behaviors": [
            "If --threads is omitted, runall uses 8 as the unified concurrency.",
            "If --batch_size is omitted, runall uses 1 for fastq_qc and quantification batching.",
            "If --signature is omitted, runall forwards signature scoring with --signature all.",
            "If --method is omitted for signature scoring, runall uses --method integration.",
            "If --mini_gene_count is omitted, runall uses --mini_gene_count 2.",
            "If --adjust_eset is omitted, runall enables --adjust_eset.",
            "If --remove_version is omitted, salmon mode still adds it to prepare_salmon and star mode still adds it to count2tpm.",
            "runall enables quanTIseq --tumor and --scale_mrna by default. Add --arrays to enable array mode.",
            "CIBERSORT quantile normalization is off by default. Add --QN True to enable it.",
            "If EPIC reference is omitted, runall uses --reference TRef.",
            "If LR_cal flags are omitted, runall uses --data_type tpm, --id_type symbol, --cancer_type pancan, and --verbose.",
            "TRUST4 is invoked from the runall output FASTQ/QC tree and defaults its input via --fqdir unless overridden.",
        ],
        "notes": [
            "runall accepts more than the top-level main.py help shows because main.py forwards unknown args into workflow/runall.py.",
            "Flags such as --index, --suffix1, --signature, --perm, --platform, --reference, --cancer_type, and TRUST4 flags are routed to sub-steps.",
            "For salmon mode, --index routes to batch_salmon. For star mode, --index routes to batch_star_count.",
        ],
    },
    "tme_profile": {
        "default_behaviors": [
            "If --signature is omitted, tme_profile forwards signature scoring with --signature all.",
            "If --method is omitted for signature scoring, tme_profile uses --method integration.",
            "If --mini_gene_count is omitted, tme_profile uses --mini_gene_count 2.",
            "If --adjust_eset is omitted, tme_profile enables --adjust_eset.",
            "If ESTIMATE platform is omitted, tme_profile uses --platform affymetrix.",
            "If MCPcounter features are omitted, tme_profile uses --features HUGO_symbols.",
            "tme_profile enables quanTIseq --tumor and --scale_mrna by default. Add --arrays to enable array mode.",
            "CIBERSORT quantile normalization is off by default. Add --QN True to enable it.",
            "If EPIC reference is omitted, tme_profile uses --reference TRef.",
            "If LR_cal flags are omitted, tme_profile uses --data_type tpm, --id_type symbol, --cancer_type pancan, and --verbose.",
        ],
        "notes": [
            "tme_profile accepts routed long flags beyond the top-level main.py help because main.py forwards unknown args into workflow/tme_profile.py.",
            "Flags are auto-routed to calculate_sig_score, cibersort, estimate, mcpcounter, quantiseq, epic, and LR_cal.",
        ],
    },
}

SECOND_STAGE_REASON_SUMMARIES: Dict[str, str] = {
    "low_current_stage_confidence": (
        "The deterministic scan could not place the directory on one workflow stage with high confidence."
    ),
    "scan_warning_present": (
        "The scan reported limits or warnings, so absence in the checklist should be treated cautiously."
    ),
    "agent_fallback_recommended": (
        "The CLI itself recommends fallback investigation because the directory looks mixed, nonstandard, or partially external."
    ),
    "external_analysis_hints_present": (
        "The directory contains external-analysis hints that may matter for interpretation but do not prove native iobrpy execution."
    ),
    "likely_iobrpy_results_detected": (
        "Some outputs look like iobrpy-style results, but they were not confirmed strongly enough to treat as ground truth."
    ),
    "reusable_existing_results_detected": (
        "Some existing results look reusable, so the agent should reason about resume versus rerun instead of assuming a fresh start."
    ),
    "existing_result_investigation_available": (
        "The CLI-native existing-result investigation found targeted candidate files that deserve human-style interpretation."
    ),
    "task_mentions_specialized_or_nondefault_functions": (
        "The task text mentions specialized or non-default functions, so the agent should widen its candidate-function judgment."
    ),
}

EXTERNAL_HINT_COMMAND_MAP: Dict[str, str] = {
    "external_hla": "hla_typing",
    "external_tcr_bcr": "trust4",
}

CLUSTER_DECONVOLUTION_INPUT_PREFERENCES: List[Dict[str, str]] = [
    {
        "id": "cibersort",
        "label": "CIBERSORT result matrix",
        "why": (
            "The clustering tutorials use CIBERSORT outputs as the default input, so this is the safest first-choice matrix when it is available."
        ),
    },
    {
        "id": "quantiseq",
        "label": "quanTIseq result matrix",
        "why": (
            "quanTIseq outputs can also support clustering, but they are usually a fallback behind CIBERSORT in the tutorial-style workflow."
        ),
    },
    {
        "id": "epic",
        "label": "EPIC result matrix",
        "why": (
            "EPIC outputs can support TME clustering when you want EPIC-based cell-fraction features instead of CIBERSORT."
        ),
    },
    {
        "id": "mcpcounter",
        "label": "MCPcounter result matrix",
        "why": (
            "MCPcounter can still be clustered, but it should not outrank a detected CIBERSORT matrix when the user asked for the default tutorial-style clustering route."
        ),
    },
    {
        "id": "estimate",
        "label": "ESTIMATE score matrix",
        "why": (
            "ESTIMATE scores can be used as a smaller feature matrix, though they are a narrower fallback than CIBERSORT-style deconvolution outputs."
        ),
    },
    {
        "id": "ips",
        "label": "IPS score matrix",
        "why": (
            "IPS outputs can support clustering as a limited score matrix, but they are usually less informative than a dedicated deconvolution matrix."
        ),
    },
]

RESOURCE_SENSITIVE_PARAMETER_NAMES = {
    "threads",
    "num_threads",
    "parallel_size",
    "num_processes",
    "batch_size",
    "t",
    "j",
}

RESOURCE_PROBE_COMMANDS = [
    "nproc",
    "free -h",
    "uptime",
    "ps -eo pcpu,pmem,comm --sort=-pcpu | head",
]

RESOURCE_SENSITIVE_DESCRIPTION = (
    "Resource-sensitive concurrency parameter: if the user did not specify it, inspect CPU cores, "
    "current load, and available memory on the execution host before choosing a value. Do not blindly "
    "use the native default or hard-code 8."
)

TASK_COMMAND_SIGNAL_SPECS: Dict[str, Dict[str, Any]] = {
    "suppa": {
        "keywords": ["suppa", "alternative splicing", "event psi", "isoform psi", "可变剪接", "可变剪切", "事件PSI", "异构体PSI"],
        "reason": "The task requests human transcript-level alternative-splicing analysis using SUPPA.",
        "question_id": "confirm_suppa_scope",
        "question": "Do you need event PSI only, or also isoform PSI using a matching GTF?",
        "question_why": "GTF enables isoform PSI. Both matrices retain all samples; phenotype selection and differential analysis are downstream user tasks.",
    },
    "runall": {
        "keywords": [
            "runall",
            "full pipeline",
            "full workflow",
            "fastq to tme",
            "from fastq",
            "whole pipeline",
            "完整流程",
            "全流程",
            "从fastq开始",
            "从原始reads开始",
        ],
        "reason": (
            "The task text suggests an end-to-end FASTQ-to-TME workflow rather than an isolated step, so runall should stay in the candidate-function set."
        ),
        "question_id": "confirm_runall_scope",
        "question": (
            "Do you want the full FASTQ-to-TME pipeline, or are you only trying to run one upstream or downstream step?"
        ),
        "question_why": (
            "This separates a true runall request from narrower QC, quantification, or downstream-matrix requests."
        ),
    },
    "fastq_qc": {
        "keywords": [
            "fastq_qc",
            "fastp",
            "quality control",
            "qc",
            "trim",
            "trimming",
            "read cleaning",
            "质控",
            "清洗",
            "去接头",
        ],
        "reason": (
            "The task text suggests FASTQ cleaning or QC rather than a complete quantification or downstream analysis workflow."
        ),
        "question_id": "confirm_fastq_qc_scope",
        "question": (
            "Do you want only FASTQ QC and cleaning, or should the analysis continue into quantification and downstream TME steps?"
        ),
        "question_why": (
            "This distinguishes a standalone QC request from runall or quantification-stage execution."
        ),
    },
    "batch_salmon": {
        "keywords": [
            "batch_salmon",
            "salmon quant",
            "salmon quantify",
            "salmon expression",
            "salmon定量",
            "salmon表达定量",
        ],
        "reason": (
            "The task text suggests the Salmon quantification stage specifically, so batch_salmon should stay visible instead of being collapsed into runall."
        ),
        "question_id": "confirm_batch_salmon_scope",
        "question": (
            "Do you want only the Salmon quantification step from FASTQ, or should the workflow continue into merge, TPM preparation, and downstream analysis?"
        ),
        "question_why": (
            "This distinguishes an isolated Salmon stage request from a full end-to-end pipeline."
        ),
    },
    "merge_salmon": {
        "keywords": [
            "merge_salmon",
            "merge salmon",
            "merge quant",
            "quant.sf",
            "合并salmon",
            "合并quant",
        ],
        "reason": (
            "The task text suggests merging existing Salmon quantification outputs rather than rerunning upstream FASTQ processing."
        ),
        "question_id": "confirm_merge_salmon_inputs",
        "question": (
            "Do you already have per-sample Salmon quantification directories and only need the merged TPM/NumReads tables?"
        ),
        "question_why": (
            "This confirms a merge-only task instead of a fresh Salmon quantification run."
        ),
    },
    "prepare_salmon": {
        "keywords": [
            "prepare_salmon",
            "salmon to tpm",
            "prepare salmon matrix",
            "salmon matrix",
            "salmon转tpm",
            "salmon结果转tpm",
        ],
        "reason": (
            "The task text suggests converting merged Salmon outputs into the cleaned downstream TPM matrix."
        ),
        "question_id": "confirm_prepare_salmon_scope",
        "question": (
            "Do you already have the merged Salmon table and need the cleaned TPM-style matrix for downstream analysis?"
        ),
        "question_why": (
            "This separates prepare_salmon from raw FASTQ quantification or already-complete downstream TPM workflows."
        ),
    },
    "batch_star_count": {
        "keywords": [
            "batch_star_count",
            "star count",
            "star quant",
            "readspergene",
            "genecounts",
            "star定量",
            "star计数",
        ],
        "reason": (
            "The task text suggests the STAR counting branch specifically, so batch_star_count should remain visible as the dedicated quantification step."
        ),
        "question_id": "confirm_batch_star_scope",
        "question": (
            "Do you want only the STAR alignment and counting step from FASTQ, or should the workflow continue into merged counts, TPM conversion, and downstream analysis?"
        ),
        "question_why": (
            "This distinguishes an isolated STAR stage request from a full pipeline run."
        ),
    },
    "merge_star_count": {
        "keywords": [
            "merge_star_count",
            "merge star count",
            "merge counts",
            "readspergene",
            "合并star计数",
        ],
        "reason": (
            "The task text suggests combining existing STAR GeneCounts outputs into one cohort-level matrix."
        ),
        "question_id": "confirm_merge_star_scope",
        "question": (
            "Do you already have per-sample STAR GeneCounts outputs and only need the merged cohort count matrix?"
        ),
        "question_why": (
            "This confirms a merge-only count-matrix task instead of rerunning STAR quantification."
        ),
    },
    "count2tpm": {
        "keywords": [
            "count2tpm",
            "counts to tpm",
            "count matrix to tpm",
            "计数转tpm",
            "counts转tpm",
        ],
        "reason": (
            "The task text suggests a STAR/count-matrix-to-TPM conversion step rather than a Salmon-based TPM workflow."
        ),
        "question_id": "confirm_count2tpm_scope",
        "question": (
            "Do you already have the merged count matrix and only need TPM conversion before downstream analysis?"
        ),
        "question_why": (
            "This distinguishes count2tpm from prepare_salmon and from broader FASTQ workflows."
        ),
    },
    "anno_eset": {
        "keywords": [
            "anno_eset",
            "annotation",
            "annotate",
            "probe",
            "probe id",
            "symbol mapping",
            "duplicate",
            "collapse duplicates",
            "annotated matrix",
            "gene symbol",
            "annot",
            "probeset",
            "probe set",
            "注释",
            "探针",
            "探针注释",
            "重复合并",
        ],
        "reason": (
            "The task text suggests identifier annotation or duplicate collapsing, which makes anno_eset a plausible matrix-preparation step."
        ),
        "question_id": "confirm_annotation_need",
        "question": (
            "Does the matrix use probe or non-symbol identifiers that need annotation or duplicate collapsing before downstream analysis?"
        ),
        "question_why": (
            "This distinguishes ordinary TPM-style downstream analysis from a preprocessing step such as anno_eset."
        ),
    },
    "mouse2human_eset": {
        "keywords": [
            "mouse2human",
            "mouse2human_eset",
            "mouse to human",
            "mouse-human",
            "mouse matrix",
            "mouse symbols",
            "mgi",
            "murine",
        ],
        "reason": (
            "The task text suggests cross-species preprocessing, which makes mouse2human_eset relevant before downstream human-focused methods."
        ),
        "question_id": "confirm_mouse_to_human_conversion",
        "question": (
            "Is the current matrix still in mouse gene symbols, and do you want a human-symbol matrix for downstream IOBRpy analysis?"
        ),
        "question_why": (
            "This confirms whether the next step is species conversion rather than direct TME analysis."
        ),
    },
    "log2_eset": {
        "keywords": [
            "log2_eset",
            "log2",
            "log transform",
            "log-transform",
            "log transformed",
            "log transformation",
            "log normalize",
            "log-normalize",
            "log转换",
            "对数转换",
            "对数矩阵",
        ],
        "reason": (
            "The task text explicitly mentions log transformation, which makes log2_eset a plausible preprocessing step."
        ),
        "question_id": "confirm_log2_transform",
        "question": (
            "Do you specifically need a log2(x+1)-style transformed matrix, or are you trying to continue with downstream analysis directly from the current matrix?"
        ),
        "question_why": (
            "This separates a matrix-transformation request from a standard downstream analysis request."
        ),
    },
    "calculate_sig_score": {
        "keywords": [
            "signature",
            "signature score",
            "pathway score",
            "ssgsea",
            "pathway",
            "gene set",
            "score matrix",
            "特征评分",
            "通路评分",
            "基因集评分",
            "signature评分",
        ],
        "reason": (
            "The task text emphasizes signatures or pathways, so calculate_sig_score may be relevant even if it is not the current narrow next step."
        ),
        "question_id": "confirm_signature_scope",
        "question": (
            "Do you want pathway or signature scores only, or do you also want the broader downstream TME workflow?"
        ),
        "question_why": (
            "This decides whether to stay with calculate_sig_score or move to a broader bundle such as tme_profile."
        ),
    },
    "tme_cluster": {
        "keywords": [
            "cluster",
            "clustering",
            "subtype",
            "subtyping",
            "cluster samples",
            "sample clusters",
            "聚类",
            "亚型",
            "分型",
        ],
        "reason": (
            "The task text suggests downstream subtype or clustering analysis, so tme_cluster is relevant."
        ),
        "question_id": "confirm_clustering_goal",
        "question": (
            "Are you trying to assign samples into TME-related clusters from existing TME or signature features?"
        ),
        "question_why": (
            "This confirms a downstream clustering goal instead of a request for TPM generation or deconvolution."
        ),
    },
    "nmf": {
        "keywords": [
            "nmf",
            "matrix factorization",
            "non-negative matrix factorization",
            "latent program",
            "decomposition",
            "分解",
            "潜在程序",
        ],
        "reason": (
            "The task text suggests factorization-style clustering or latent-program discovery, so nmf is relevant."
        ),
        "question_id": "confirm_nmf_goal",
        "question": (
            "Do you want an NMF-style decomposition and cluster selection workflow rather than the direct tme_cluster route?"
        ),
        "question_why": (
            "This separates NMF-specific downstream analysis from simpler clustering."
        ),
    },
    "bayesprism": {
        "keywords": [
            "bayesprism",
            "single-cell reference",
            "single cell reference",
            "scrna",
            "single-cell",
            "single cell",
            "单细胞参考",
            "单细胞ref",
            "贝叶斯反卷积",
        ],
        "reason": (
            "The task text suggests a BayesPrism-style Bayesian deconvolution branch, which can use the bundled reference by default or a custom single-cell reference when the user wants to override it."
        ),
        "question_id": "confirm_bayesprism_reference",
        "question": (
            "Do you want BayesPrism specifically, and should it use the bundled reference or a custom single-cell reference?"
        ),
        "question_why": (
            "BayesPrism is an optional branch outside the default bundle, and the agent should distinguish bundled-reference use from a custom-reference override."
        ),
    },
    "hla_typing": {
        "keywords": [
            "hla",
            "hla typing",
            "typing",
            "spechla",
            "hla分型",
            "分型",
        ],
        "reason": (
            "The task text suggests HLA analysis, so hla_typing should stay in the candidate-function set when relevant."
        ),
        "question_id": "confirm_hla_input_type",
        "question": (
            "Do you have direct BAM files for batch HLA typing, a single indexed alignment for read extraction, or existing HLA results for interpretation?"
        ),
        "question_why": (
            "This distinguishes a native hla_typing run from reuse of external HLA outputs."
        ),
    },
    "trust4": {
        "keywords": [
            "trust4",
            "tcr",
            "bcr",
            "vdj",
            "repertoire",
            "clonotype",
            "airr",
            "组库",
            "克隆型",
            "免疫组库",
        ],
        "reason": (
            "The task text suggests immune-repertoire analysis, so trust4 should stay in the candidate-function set when relevant."
        ),
        "question_id": "confirm_trust4_input_type",
        "question": (
            "Are you trying to run repertoire reconstruction from FASTQ or BAM inputs, or are you only interpreting existing TCR/BCR outputs?"
        ),
        "question_why": (
            "This distinguishes a native trust4 run from reuse of external repertoire outputs."
        ),
    },
    "tme_profile": {
        "keywords": [
            "tme_profile",
            "tme profile",
            "tpm to tme",
            "downstream tme",
            "microenvironment profiling",
            "下游tme",
            "微环境分析",
            "从tpm开始",
        ],
        "reason": (
            "The task text suggests a TPM-to-TME downstream bundle rather than raw FASTQ quantification or a single downstream method."
        ),
        "question_id": "confirm_tme_profile_scope",
        "question": (
            "Do you want the broader TPM-to-TME bundle from an existing TPM matrix, or only one downstream method such as CIBERSORT, signature scoring, or LR_cal?"
        ),
        "question_why": (
            "This distinguishes tme_profile from single-method downstream commands and from runall."
        ),
    },
    "cibersort": {
        "keywords": [
            "cibersort",
            "lm22",
            "cell fraction",
            "fraction deconvolution",
            "cibersort反卷积",
        ],
        "reason": (
            "The task text suggests CIBERSORT specifically, so the agent should keep the single-method command visible instead of jumping straight to the broader tme_profile bundle."
        ),
        "question_id": "confirm_cibersort_only",
        "question": (
            "Do you want only CIBERSORT output from the current TPM-like matrix, or would you rather run the broader tme_profile bundle?"
        ),
        "question_why": (
            "This separates a method-specific CIBERSORT request from a multi-method downstream TME analysis."
        ),
    },
    "IPS": {
        "keywords": [
            "ips",
            "immunophenoscore",
            "immunopheno",
            "免疫评分",
            "免疫表型评分",
        ],
        "reason": (
            "The task text suggests Immunophenoscore-specific scoring, so the agent should keep the standalone IPS command available."
        ),
        "question_id": "confirm_ips_only",
        "question": (
            "Do you want only IPS scoring from the current matrix, or should the analysis expand to the broader tme_profile bundle?"
        ),
        "question_why": (
            "This distinguishes a standalone IPS request from the default multi-method TME workflow."
        ),
    },
    "estimate": {
        "keywords": [
            "estimate",
            "stromal score",
            "immune score",
            "tumor purity",
            "estimate评分",
        ],
        "reason": (
            "The task text suggests ESTIMATE-style stromal or immune scoring, so the single-method estimate command should remain available."
        ),
        "question_id": "confirm_estimate_only",
        "question": (
            "Do you want only ESTIMATE scores, or do you want the broader tme_profile bundle from the current TPM-like matrix?"
        ),
        "question_why": (
            "This separates a standalone ESTIMATE request from a multi-method TME workflow."
        ),
    },
    "mcpcounter": {
        "keywords": [
            "mcpcounter",
            "mcp counter",
            "abundance score",
            "丰度评分",
        ],
        "reason": (
            "The task text suggests MCPcounter specifically, so the agent should keep the standalone method visible and confirm identifier handling."
        ),
        "question_id": "confirm_mcpcounter_scope",
        "question": (
            "Do you want only MCPcounter scores from the current matrix, and do the matrix rows use the identifier namespace that MCPcounter expects?"
        ),
        "question_why": (
            "MCPcounter is method-specific and its identifier namespace matters, so the agent should not silently substitute another downstream route."
        ),
    },
    "quantiseq": {
        "keywords": [
            "quantiseq",
            "quan tiseq",
            "quanTIseq",
            "quantiseq反卷积",
        ],
        "reason": (
            "The task text suggests quanTIseq specifically, so the agent should keep the standalone command visible instead of assuming the whole bundle is required."
        ),
        "question_id": "confirm_quantiseq_only",
        "question": (
            "Do you want only quanTIseq output from the current TPM-like matrix, or do you want the broader tme_profile bundle?"
        ),
        "question_why": (
            "This distinguishes a single-method quanTIseq request from the default downstream bundle."
        ),
    },
    "epic": {
        "keywords": [
            "epic",
            "epic deconvolution",
            "epic反卷积",
        ],
        "reason": (
            "The task text suggests EPIC specifically, so the standalone EPIC command should remain visible."
        ),
        "question_id": "confirm_epic_only",
        "question": (
            "Do you want only EPIC output from the current TPM-like matrix, or should the analysis expand to the broader tme_profile bundle?"
        ),
        "question_why": (
            "This separates a method-specific EPIC request from a multi-method downstream TME run."
        ),
    },
    "LR_cal": {
        "keywords": [
            "lr_cal",
            "ligand receptor",
            "ligand-receptor",
            "cell communication",
            "配体受体",
            "细胞通讯",
        ],
        "reason": (
            "The task text suggests ligand-receptor analysis specifically, so LR_cal should remain visible as the direct command."
        ),
        "question_id": "confirm_lr_scope",
        "question": (
            "Do you want only ligand-receptor scoring from the current TPM-like matrix, or are you looking for the broader downstream TME bundle?"
        ),
        "question_why": (
            "This distinguishes a direct LR_cal request from a broader downstream workflow."
        ),
    },
    "mouse2human_eset": {
        "keywords": [
            "mouse2human",
            "mouse2human_eset",
            "mouse to human",
            "mouse-human",
            "mouse matrix",
            "mouse symbols",
            "mgi",
            "murine",
            "小鼠转人",
            "鼠转人",
        ],
        "reason": (
            "The task text suggests cross-species preprocessing, which makes mouse2human_eset relevant before downstream human-focused methods."
        ),
        "question_id": "confirm_mouse_to_human_conversion",
        "question": (
            "Is the current matrix still in mouse gene symbols, and do you want a human-symbol matrix for downstream IOBRpy analysis?"
        ),
        "question_why": (
            "This confirms whether the next step is species conversion rather than direct TME analysis."
        ),
    },
    "extract_hla_read": {
        "keywords": [
            "extract_hla_read",
            "extract hla",
            "hla read extraction",
            "提取hla",
            "提取hla reads",
        ],
        "reason": (
            "The task text suggests the BAM-to-HLA-read extraction step specifically, so extract_hla_read should remain visible."
        ),
        "question_id": "confirm_extract_hla_read_scope",
        "question": (
            "Are you starting from sorted and indexed BAM/CRAM files and only need the HLA-read extraction step before SpecHLA?"
        ),
        "question_why": (
            "This distinguishes extract_hla_read from the batch hla_typing wrapper and from direct single-sample SpecHLA runs."
        ),
    },
    "spechla": {
        "keywords": [
            "spechla",
            "spec hla",
            "single-sample hla",
            "单样本hla",
        ],
        "reason": (
            "The task text suggests a direct per-sample SpecHLA run rather than the batch hla_typing wrapper."
        ),
        "question_id": "confirm_spechla_scope",
        "question": (
            "Are you trying to run SpecHLA for one sample from paired FASTQ inputs, rather than the batch hla_typing workflow over a BAM directory?"
        ),
        "question_why": (
            "This distinguishes single-sample SpecHLA execution from batch HLA typing and BAM-side extraction."
        ),
    },
}

FULL_PIPELINE_COMMANDS = {"runall"}

RAW_FASTQ_STAGE_COMMANDS = {"fastq_qc", "batch_salmon", "batch_star_count"}

SALMON_STAGE_COMMANDS = {"merge_salmon", "prepare_salmon"}

STAR_STAGE_COMMANDS = {"merge_star_count", "count2tpm"}

MATRIX_PREPARATION_COMMANDS = {"anno_eset", "mouse2human_eset", "log2_eset"}

DOWNSTREAM_BUNDLE_COMMANDS = {"tme_profile"}

DOWNSTREAM_SINGLE_METHOD_COMMANDS = {
    "calculate_sig_score",
    "cibersort",
    "IPS",
    "estimate",
    "mcpcounter",
    "quantiseq",
    "epic",
    "LR_cal",
    "bayesprism",
}

CLUSTERING_COMMANDS = {"tme_cluster", "nmf"}

HLA_COMMANDS = {"extract_hla_read", "spechla", "hla_typing"}

REPERTOIRE_COMMANDS = {"trust4"}

DECONVOLUTION_METHOD_COMMANDS = {"cibersort", "IPS", "estimate", "mcpcounter", "quantiseq", "epic", "bayesprism"}

DOWNSTREAM_MATRIX_COMMANDS = DOWNSTREAM_BUNDLE_COMMANDS | DOWNSTREAM_SINGLE_METHOD_COMMANDS

DECONVOLUTION_METHOD_EVIDENCE_IDS = {
    "cibersort": "cibersort",
    "IPS": "ips",
    "estimate": "estimate",
    "mcpcounter": "mcpcounter",
    "quantiseq": "quantiseq",
    "epic": "epic",
    "bayesprism": "bayesprism",
}

SALMON_STAGE_DIR_NAMES = ("11-salmon", "02-salmon")

STAR_STAGE_DIR_NAMES = ("04-star", "02-star")

PIPELINE_ROOT_MARKERS = (
    "11-salmon",
    "04-star",
    "03-tpm",
    "26-tme-profile-iobrpy",
    "22-tme",
    "13-hla",
    "19-mixcr",
    "02-fastq",
    "03-fastp",
    "02-salmon",
    "02-star",
    "01-qc",
    "07-TCRBCR",
)
