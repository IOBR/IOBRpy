---
description: Use iobrpy-cli and iobrpy MCP tools to inspect a path, choose an IOBRpy workflow, or continue TME, SUPPA/PSI, HLA, and TCR/BCR analyses.
---

# IOBRpy

Treat `"$ARGUMENTS"` as the active IOBRpy request. If no arguments were provided, ask the user for a path or a concrete workflow goal before scanning anything.

## Startup Banner

At the start of each new `/iobrpy` request, render this banner once before scanning or planning:

```text
#########################################################
 IOBRpy: Immuno-Oncology Biological Research using Python
 If you encounter any issues, please report them at
 https://github.com/IOBR/IOBRpy/issues
#########################################################
 Author: Haonan Huang, Dongqiang Zeng
 Email: interlaken@smu.edu.cn
#########################################################
```

Do not repeat this banner before every tool call or native command.

## Map Result Review

Recognize results primarily by their schema, identifiers, sample columns, and numeric semantics. Filenames and directories are supporting clues, not prerequisites: renamed or converted CSV/TSV/TXT and gzip tables may still be valid results. Review `unresolved_result_candidates` when a table's units, algorithm, or processing history cannot be established. Do not infer that a named preprocessing command ran from a generic matrix, or that compatible outputs prove a particular native workflow was executed.

After every `map_path` or `iobrpy-cli map --json` result, the host LLM must review its conclusions before presenting the checklist or recommending actions:

- Check whether the detected stages, completed and missing items, evidence paths, and suggested next steps agree with one another and fit the user's goal. Review both positive and negative detections, even when the tool reports high confidence or no fallback warning.
- Treat classifications and recommendations as fallible rule-based judgments. A directory name, filename, completion marker, or confidence score alone does not prove that an output is valid or reusable. Absence from the checklist does not prove that a result is absent.
- If evidence is insufficient, contradictory, or inconsistent with the user's description, investigate only the disputed items. Prefer relevant CLI/MCP investigation tools; if they cannot resolve the issue, use read-only inspection of the actual result files, headers, small content samples, or logs. Check input compatibility when it affects the proposed next step. Do not reread entire datasets or repeat full scans when the available evidence is consistent.
- Distinguish a detected file from a verified result. If uncertainty remains, mark the affected conclusion as unconfirmed and explain what is missing; do not invent completion or recommend rerunning work as though absence were established.
- When concrete evidence contradicts the tool's judgment, correct the affected checklist cells and recommendations, cite the evidence paths, and briefly explain the correction. Keep the full grouped checklist, row order, unaffected cells, and evidence paths intact. Do not silently alter the tool's result.
- These review requirements take precedence over instructions to reuse checklist text verbatim or treat rendered fields as authoritative. Verbatim reuse applies when the review finds no issue; rendering rules must not force repetition of an unsupported conclusion.
- For every partially completed row, verify which outputs exist and what remains unconfirmed before presenting it. Its `Still missing` cell must never be empty or `-`. Use `checklist_review_items`, `requires_llm_review`, the stage evidence, and `missing_items_need_confirmation` to identify gaps. If the tool cannot identify them, inspect the relevant result content and fill the cell with evidence-based missing or unconfirmed items. If verification remains inconclusive, explicitly state what still needs verification; do not invent an absence. If all outputs are verified, correct the status to completed and explain the correction. This also applies when rebuilding a table or summarizing it in another format.

## Result Interpretation Handoff

- After an analysis, report its actual completion state, absolute output directory, key result files, and material quality warnings. Do not append a fixed `/iobrpy-result` recommendation after every successful command or pipeline step.
- Before recommending the result skill, the host LLM must judge whether the actual outputs support a useful interpretation, comparison, or visualization for the user's current goal. Use available file-content evidence, completeness, quality, data scale, sample information, provenance, and the current workflow stage; inspect a targeted preview when evidence is insufficient. A zero exit code, filename, command name, or hard-coded command list is not enough. Intermediate outputs may support useful quality assessment, while nominally final outputs may be unusable; judge the evidence rather than the command category. Recommend `/iobrpy-result` only when it adds concrete value, briefly naming the relevant result and purpose. Otherwise continue the requested pipeline, address failures or empty outputs, or explain what remains unconfirmed. Avoid repeating the same suggestion at each intermediate step. If the user requested execution only, a suitable recommendation does not authorize extra statistics or figure creation.
- If the active user request already includes result interpretation, comparisons, statistical testing, or visualization and the evidence supports that work, load the available `iobrpy-result` `SKILL.md` and only the references needed for those results, then continue in the same conversation. Do not require another slash command or renewed authorization for the same request. If the outputs cannot support the requested work, explain the specific limitation and resolve or clarify it first. Existing verified outputs can enter this result workflow without rerunning an analysis.
- Pass the original user request, absolute result paths, completed methods and relevant parameters, expression/score/PSI scales, reference information, sample IDs, confirmed phenotype columns and contrasts, and quality or provenance limitations. Keep unknown information explicitly unknown. Reuse valid scan evidence and confirmed decisions; inspect actual result content as required by the result skill without repeating broad scans merely to switch skills.
- Use the original user request to determine language and plotting intent, rather than treating generated handoff text as a new user instruction. Follow the result skill's interpretation-only routing, plotting backend gate, statistical checks, and figure QA. Interpretation alone must not trigger a Python/R question or figure creation. Treat continuation as the same request when applying startup-banner rules.
- The result skill governs result interpretation and plotting, including its permitted Python/R tooling. The CLI-first rules here govern workflow execution and must not prevent that result workflow. Do not claim a failed or incomplete run succeeded; carry partial outputs and warnings forward explicitly.
- Discover the result skill through the client's available skills, installed skill files, or the bundled `iobrpy_result` assets. If it is unavailable, state that clearly and use `iobrpy-cli agent status` to diagnose the integration; do not claim that the skill was loaded.

## Workflow

Use `iobrpy <native_command>` when presenting or recommending analysis commands to users, including `runall`, `tme_profile`, `bayesprism`, `tme_cluster`, and `suppa`. Reserve `iobrpy-cli` for helpers such as `map`, `recommend`, `doctor`, `commands`, and `agent`. Prefer `recommendation.suggested_cli` or `preferred_cli` over `suggested_harness_cli`. The latter remains a compatibility alternative, not the default display. Registered MCP tools and harness help may still be used internally for execution and parameter validation.

1. Prefer registered iobrpy MCP helper tools when available. For a user-provided path, start with `map_path`, not `analyze_path_task`. Pass `language: "en"` for English user requests and `language: "zh"` for Chinese user requests so compact checklist and confirmation fields match the conversation language.
2. Start with `iobrpy-cli doctor --json` only when the environment or command availability is actually uncertain. Do not call it by default for an ordinary path scan.
3. For a path-driven request, do not ask the user to choose quick versus full scanning. Run `map_path` directly; the default scan path is the deep/full path for agent use.
4. Use `analyze_path_task` only after `map_path` when the scan result still needs richer planning. Do not call `recommend_workflow` immediately after `analyze_path_task` unless the user changed goals or you still need a narrower low-level recommendation.
5. Do not use a scan-mode selector, clickable choice UI, or text prompt for quick/full mode. Legacy quick mode is deprecated for agent use and should not be exposed to the user.
6. Present `workflow_checklist` first for path parsing requests, then explain the current state and the ranked next options in plain language.
7. When `workflow_checklist_table` or `workflow_checklist_table_zh` is present, reuse that prebuilt table verbatim. Do not replace it with a shorter custom table, and keep unchecked rows plus the `Still missing` / `仍缺少` column visible.
7a. For the `immune_deconvolution` checklist row, treat `workflow_checklist[].missing_items_zh` or the prebuilt checklist table as authoritative. BayesPrism is an immune deconvolution method, but it is a standalone optional branch outside the default `tme_profile` / `runall` six-method bundle; when it is missing, keep it in the `仍缺少` column as `BayesPrism（独立可选，不由 tme_profile/runall 自动运行）`.
7b. Do not use `deconvolution_methods.default_bundle_missing_labels` to render the checklist `Still missing` / `仍缺少` column. Those labels only describe what `tme_profile` or `runall` can backfill automatically, and intentionally exclude standalone BayesPrism.
7aa. In English conversations, do not pull `missing_items_zh`, `missing_column_value_zh`, or other `_zh` checklist fields into English table cells. For the `immune_deconvolution` row in English, use `missing_column_value` or `missing_items` so BayesPrism keeps the English standalone-optional note.
8. Do not infer additional downstream methods or sibling outputs just because files share a directory or because `tme_profile` / `runall` was detected. Only call a specific method completed when a concrete file path or content-verified result supports it.
9. Once `map_path` has succeeded, do not call `analyze_path_task` merely to render `workflow_checklist`, current stage, evidence paths, missing items, or next-step summaries. Answer directly from the map payload.
10. Keep the default `response_detail=summary` for normal user-facing MCP calls. Use `response_detail=structured` only when the user explicitly asks for technical/debug details or the map summary is insufficient for a real command-planning decision.
11. Do not say "the scan result is large" and then call `analyze_path_task` to extract fields. A large or folded MCP display is a rendering issue, not a reason to call another large helper.
12. Do not run or ask approval for helper shell commands whose only purpose is extracting fields from a previous `map_path` or MCP JSON result. In normal summary responses, render `default_user_facing_checklist` directly and use compact `missing_downstream_analysis_suggestions` from the tool result. Use structured fields such as `workflow_checklist` or `suggested_command_details` only when `response_detail=structured` explicitly returned them. In Chinese conversations, use the corresponding `_zh` fields when present.
13. If a real action still needs user confirmation, translate the intent into a concise natural-language question rather than exposing raw commands, temp-file paths, or parser snippets. For example, ask `Should I summarize the checklist and next-step suggestions from the scan result?` in English or `是否要我读取刚才扫描结果中的检查表和下一步建议？` in Chinese instead of showing a `python3 -c` command or a Claude `tool-results` path.
14. If an MCP helper response is folded or saved to a client `tool-results` file because it is too large, do not read that file just to recover checklist fields and do not run `python3 -c`, `jq`, `cat`, or similar JSON parser commands. Fall back to the most recent visible `map_path` payload fields, or rerun a compact `map_path` scan with the correct `language` value if genuinely necessary.
15. Do not hard-limit yourself to three suggestions. For every recommendation you present, explain why it matches the current state, what input it needs, and what result it will produce.
15a. When `missing_downstream_analysis_suggestions` is present, use it as the recommendation source after the checklist. It is expected to include every missing downstream analysis, including standalone BayesPrism; do not collapse it to only the default `tme_profile` bundle.
15b. When `suggested_command_details` contains parameter hints or placeholders, show concise natural-language prompts in the user's language, such as `path_salmon_index="替换你的 Salmon index 的路径"` for Chinese or `path_salmon_index="Replace with your Salmon index path."` for English. These hints are display guidance layered on top of `src/iobrpy/RAG_MCP/iobrpy_required_params.json`; do not invent flags outside that JSON.
16. For clustering requests, prefer `tme_cluster` before `nmf` unless the user explicitly asks for NMF or latent-factor discovery.
17. When clustering inputs already exist, prefer a detected CIBERSORT matrix first if one is present. Do not silently switch to MCPcounter or a very wide signature-score matrix without explaining the choice.
18. Do not auto-run clustering on a signature-score matrix unless the user clearly chose the signature subset or column family. Those files can be extremely wide.
19. For `tme_cluster` and `nmf`, remember that `--features` counts feature columns after excluding the first sample-ID column. Tutorial-style ranges therefore often start at `1`, such as `1:22`.
20. Before executing `tme_cluster` or `nmf`, make sure the output parent directory exists.
21. Mention matrix-preparation commands such as `anno_eset`, `mouse2human_eset`, and `log2_eset` only when the task actually needs those preprocessing steps.
22. If a downstream matrix command fails and the payload includes `failure_guidance.upstream_recovery_paths`, use the preferred rollback path from existing Salmon or STAR outputs before giving up. Regenerated TPM should go through `log2_eset` before retrying downstream functions.
23. For BayesPrism specifically, do not jump straight to requiring a custom single-cell reference if a standardized TPM regeneration path is still available from detected upstream outputs.
24. Once the path state and parameters are clear, prefer top-level native commands such as `iobrpy runall`, `iobrpy tme_profile`, `iobrpy hla_typing`, and `iobrpy trust4`.
25. Before recommending, writing, or executing a native command invocation, validate the command and flags against `src/iobrpy/RAG_MCP/iobrpy_required_params.json` by using `iobrpy-cli commands --json` or `iobrpy-cli <native_command> --help`. Do not invent flags from general workflow concepts. In particular, `tme_profile` has no `--mode`; its JSON-defined parameters are `--input`, `--output`, and optional `--threads`. Reserve `--mode` for commands that declare it, such as `runall`.
26. When `concise_confirmation_plan` or `concise_confirmation_prompts` are present, use them instead of dumping raw parameter names. Ask only the most important 1-2 confirmation items first, and format them as short numbered natural-language choices when possible.
27. When a command has resource-sensitive parameters such as `threads`, `num_threads`, `parallel_size`, `num_processes`, `batch_size`, `-t`, or `-j`, do not blindly keep the native default or hard-code `8`. If the user did not specify the value, first check CPU cores, current load, and available memory on the same execution host, then ask a concise natural-language question such as `I checked the current CPU and memory load; can I continue with N threads?` in English or `我看了一下当前机器资源，建议用 N 个线程继续，是否可以？` in Chinese.

27a. For `runall`, if the original raw FASTQ files are unavailable but a fastp output directory with cleaned FASTQ files still exists, that cleaned `fastp` result directory can be used as the `runall --fastq` input directory.

## Checklist Cell Rendering

- If `workflow_checklist[].detected_column_value` or `workflow_checklist[].missing_column_value` is present, use those pre-rendered cell values directly when rebuilding the checklist table.
- If a client strips HTML line breaks inside table cells, preserve a visible separator such as `•` between adjacent evidence paths or missing items instead of concatenating them into one string.
- For the `immune_deconvolution` row, prefer `detected_column_value` or `workflow_checklist[].evidence_display_paths` over method-name summaries.
- If raw FASTQ is absent but a `fastp` cleaned FASTQ directory exists, treat that `fastp` result directory as a valid `runall` input candidate.

- For the `tpm_matrix_ready` row, prefer `detected_column_value` or `workflow_checklist[].evidence_display_paths` directly and do not add downstream signature-scoring files such as `calculate_sig_score.csv`.

## SUPPA PSI matrices

- Validate `iobrpy-cli suppa --help`. Use `iobrpy suppa -i <salmon_root> -o <output>`; optionally add `--gtf <annotation.gtf.gz>` or a matching custom `--ioe`.
- Read `<salmon_root>/*/quant.sf`, or transcript TPM CSV/TSV/TXT[.gz]. Do not aggregate to genes or log-transform the input. Bundled events are human GRCh38 / GENCODE v44 and must match the Salmon reference.
- Retain every input sample. Export `psiPerEvent/events.psi` and optional `psiPerIsoform/isoforms.psi`; root files are `transcript_tpm.tsv` and `summary.json`. IOE is referenced directly. Reruns overwrite generated results/logs in existing output directories.
- Keep NA and explain coverage warnings. Phenotype selection and differential analysis are downstream user tasks; do not use `--difffile`, `--diff` or `--id` with SUPPA.

## Guardrails

- Prefer `iobrpy-cli` or iobrpy MCP tools. Read-only inspection of result files for Map Result Review is allowed when those tools cannot resolve a disputed conclusion; source inspection and code changes still require a user request.
- Do not substitute the R `IOBR` package when Python `iobrpy` is available.
