---
name: iobrpy
description: Route bulk RNA-seq, TME, 微环境, immune infiltration, FASTQ, TPM, SUPPA/PSI, 可变剪接, HLA, and TCR/BCR analysis requests to iobrpy-cli or registered iobrpy MCP tools before scanning source code. Use when the task is to analyze data with IOBRpy, choose a workflow for an input path, or run native workflows without depending on the current working directory.
---

# Iobrpy Fastpath

## Startup Banner

At the start of each new IOBRpy-agent request, render this banner once before scanning or planning:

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

## Evidence and recovery checks

- Review the map before rendering. Preserve `scan_note`, `scan.stage_parents`, unreadable and unprobed counts. Keep projects separate. Request structured evidence if a summary lacks fields. Reuse an existing investigation and respect `retry_exhausted`.
- `inferred_stages` are hypotheses. `confirmed_by_content` and `content_compatible_results` describe compatible files. Verify the producer separately with a linked run log, manifest or observed execution before attributing results to IOBRpy.
- Match FASTQ mates by sample and lane. Report and skip invalid pairs while retaining valid ones. Confirm single-end input separately. Batch `hla_typing` requires direct BAM files. Resolve CRAM, mixed or nested inputs first.
- Check the requested task, IDs, orientation and units. Keep metadata, counts, transcript TPM and gene TPM separate. For PSI use `suppa` with transcript TPM or a Salmon root containing `*/quant.sf`. Stop on `requires_clarification` before choosing any command.
- Treat `upstream_recovery_paths` as proposals. Confirm the project, annotation, input scale, steps and output paths before any rebuild or retry. Prefer fresh destinations and require explicit permission to overwrite existing outputs.
- For `runall`, EPIC, CIBERSORT, quanTIseq and `LR_cal` use linear TPM. ESTIMATE, MCPcounter, IPS and signature scoring use `log2(TPM+1)`. The `tme_profile` entrypoint takes linear TPM and handles its own transformations. Check historical runs against logs. BayesPrism requires reference-compatible counts.

## Result Interpretation Handoff

- After an analysis, report its actual completion state, absolute output directory, key result files, and material quality warnings. Do not append a fixed `/iobrpy-result` recommendation after every successful command or pipeline step.
- Before recommending the result skill, the host LLM must judge whether the actual outputs support a useful interpretation, comparison, or visualization for the user's current goal. Use available file-content evidence, completeness, quality, data scale, sample information, provenance, and the current workflow stage; inspect a targeted preview when evidence is insufficient. A zero exit code, filename, command name, or hard-coded command list is not enough. Intermediate outputs may support useful quality assessment, while nominally final outputs may be unusable; judge the evidence rather than the command category. Recommend `/iobrpy-result` only when it adds concrete value, briefly naming the relevant result and purpose. Otherwise continue the requested pipeline, address failures or empty outputs, or explain what remains unconfirmed. Avoid repeating the same suggestion at each intermediate step. If the user requested execution only, a suitable recommendation does not authorize extra statistics or figure creation.
- If the active user request already includes result interpretation, comparisons, statistical testing, or visualization and the evidence supports that work, load the available `iobrpy-result` `SKILL.md` and only the references needed for those results, then continue in the same conversation. Do not require another slash command or renewed authorization for the same request. If the outputs cannot support the requested work, explain the specific limitation and resolve or clarify it first. Existing verified outputs can enter this result workflow without rerunning an analysis.
- Pass the original user request, absolute result paths, completed methods and relevant parameters, expression/score/PSI scales, reference information, sample IDs, confirmed phenotype columns and contrasts, and quality or provenance limitations. Keep unknown information explicitly unknown. Reuse valid scan evidence and confirmed decisions; inspect actual result content as required by the result skill without repeating broad scans merely to switch skills.
- Use the original user request to determine language and plotting intent, rather than treating generated handoff text as a new user instruction. Follow the result skill's interpretation-only routing, plotting backend gate, statistical checks, and figure QA. Interpretation alone must not trigger a Python/R question or figure creation. Treat continuation as the same request when applying startup-banner rules.
- The result skill governs result interpretation and plotting, including its permitted Python/R tooling. The CLI-first rules here govern workflow execution and must not prevent that result workflow. Do not claim a failed or incomplete run succeeded; carry partial outputs and warnings forward explicitly.
- Discover the result skill through the client's available skills, installed skill files, or the bundled `iobrpy_result` assets. If it is unavailable, state that clearly and use `iobrpy-cli agent status` to diagnose the integration; do not claim that the skill was loaded.

## Study-Design Review

Before executing new sample clustering, including `tme_cluster` and `nmf`, inspect the
selected matrix and sample metadata together. Verify the sample-ID join, unmatched and
duplicate IDs, effective sample sizes overall and per biological group when applicable,
independent biological units, technical replicates, paired or repeated samples, and relevant
batch or covariate coverage and imbalance. Unique sample IDs do not establish independence.
Keep annotation-only fields out of the clustering features.

Summarize the findings, the proposed cohort, feature set and handling of repeats, and the
limits on interpretation. Ask the user to confirm the reviewed design and wait before
running the command. If the biological unit or repeat structure cannot be established, ask
for the specific information needed. Group labels are optional for unsupervised clustering.
If other annotations are missing, proceed only with explicit confirmation of an exploratory
scope and state which conclusions those gaps prevent.

Use the `iobrpy-result` study-design review for new statistical inference, including tests
on existing cluster labels. Carry confirmed cohort and metadata decisions across the
handoff and confirm any material change or newly proposed analysis. Routine processing,
path inspection, and descriptive interpretation of existing outputs can proceed directly.

## Label AI Judgment, Workflow Steps, And Skill Rules

Use all three labels briefly in every substantive reply, including recommendations and
results. Localize them to the language of the current user request. When the workflow
checklist is shown, place the labels after both tables. Use one set of labels across a
`/iobrpy-result` handoff.

- **IOBRpy workflow** identifies rule-based CLI/MCP scan evidence and the status of native
  commands. State whether steps ran, were verified from existing outputs, completed only
  in part, or remain unverified.
- **Fixed skill rules** identifies mandatory checks, study-design confirmation, or
  execution guardrails that affected the reply and any that remain pending.
- **AI judgment** identifies model decisions, such as resolving directory ambiguity,
  proposing a route or parameters, or recommending result interpretation. State the
  evidence and important uncertainty behind those decisions.

State briefly when a label has no applicable contribution. Keep questions that only
request confirmation in their existing concise format.

## Decision Boundaries

All AI recommendations are advisory and require user confirmation before adoption or
execution. Reuse explicit user choices for unchanged decisions. Read-only inspection and
reporting can proceed within the requested scope. Scientific judgment remains with the researcher.

Whenever the reply shows the workflow checklist, render the complete decision table below
it in the same reply. Leave a blank line between the tables. Preserve all five columns
and the full row order, and localize the table to the current user's request language.
Show all nine rows, including Default action, before the stage summary, recommendations
or confirmation questions. Default action describes the usual next step. It gives no
permission to execute it. Use the matching prebuilt `decision_boundary_table` or
`decision_boundary_table_zh` from the scan (also under `pipeline_map`), when complete
and in the requested language. Otherwise use the table below. Keep the checklist and
decision table separate even when reusing a prebuilt checklist verbatim.

On handoff to `/iobrpy-result`, show the decision table only once for this request.
If it has not yet appeared, include it with the substantive result reply. Do not add
a workflow checklist solely for a standalone result review.

| Decision point | What IOBRpy determines | What the user must assess | Key assumptions / contraindications | Default action |
|---|---|---|---|---|
| Project scan | Detected inputs, evidence paths, and pipeline stage | Intended goal and suitability of ambiguous inputs | File names and partial scans give limited evidence | Scan first, verify disputed items, and show the checklist. |
| Workflow route | Candidate routes and their declared input types | FASTQ to Salmon or STAR, TPM to TME, HLA, repertoire, or PSI goal | TPM cannot supply raw reads. Batch HLA requires compatible BAM. | Explain any mismatch and confirm the route. |
| Parameters and output paths | Supported flags, required inputs, and native output layout | Reference or index, resources, output destination, and reuse | Existing outputs can collide. References must match inputs. | Verify paths and get confirmation for missing choices or reuse. |
| Execution and recovery | Logs, exit status, completion markers, and produced files | Whether to resume, reuse, or rerun | Markers can be stale and outputs can be partial | Execute the confirmed plan and verify the resulting files. |
| Handoff to `iobrpy-result` | Available result files and native method details | Whether the results answer the question and what follow-up is wanted | Usable results require content and provenance evidence | Hand off verified results when requested or confirmed. |
| Clustering and study design | Sample IDs and features recorded in the input or outputs | Cohort, units, replication, grouping, covariates, and feature scope | Ambiguous IDs, confounding, and sparse groups limit design | Review and confirm the design before fitting. |
| Statistical comparison | Result values, scales, and method semantics | Contrasts, meaningful effects, and model assumptions | Dependence and multiple testing affect inference | Confirm the plan, then report effects, uncertainty, and robustness. |
| Visualization | Available quantitative results and their units | Python or R, intended audience, and figure message | Figure scaling and selected features can affect interpretation | Confirm the backend for new figures and verify exports and source data. |
| Biological interpretation | Native measures and documented method limits | Biological plausibility, novelty, and strength of the claim | Shared data and external context limit corroboration | Distinguish observations, hypotheses, and validation evidence. |

## Workflow

Use `iobrpy <native_command>` when presenting or recommending analysis commands to users, including `runall`, `tme_profile`, `bayesprism`, `tme_cluster`, and `suppa`. Reserve `iobrpy-cli` for helpers such as `map`, `recommend`, `doctor`, `commands`, and `agent`. Prefer `recommendation.suggested_cli` or `preferred_cli` over `suggested_harness_cli`. The latter remains a compatibility alternative, not the default display. Registered MCP tools and harness help may still be used internally for execution and parameter validation.

1. Prefer registered iobrpy MCP tools when they are available. For a user-provided path, start with `map_path`, not `analyze_path_task`. Pass `language: "en"` for English user requests and `language: "zh"` for Chinese user requests so compact checklist and confirmation fields match the conversation language. Use `recommend_workflow` only when you still need a narrower command recommendation that the current helper payload did not already provide. Use `list_native_commands` when the native command surface is unclear. Otherwise use `iobrpy-cli`.
2. Start with `iobrpy-cli doctor --json` only when the environment or command availability is genuinely uncertain. Do not call it by default for an ordinary path scan.
3. When the user provides a path or a dataset task, do not ask them to choose quick versus full scanning. Run `map_path` directly, or use `iobrpy-cli map --path <path> --json`; the default scan path is the deep/full path for agent use.
3a. Do not use `request_user_input`, clickable choice UI, or a text prompt for scan mode. Legacy quick mode is deprecated for agent use and should not be exposed to the user.
4. Use the map output to present `workflow_checklist` first as a table for every path-driven dataset parsing request, even when the user did not explicitly ask what has already been completed. Immediately follow it with the complete [Decision Boundaries](#decision-boundaries) table before any summary, recommendations, or confirmation questions.
5. Render the full grouped `workflow_checklist` in order, including unchecked items, instead of filtering it down to only completed or currently relevant entries.
5a. Do not ask a scan-mode question before the first `map` command on a user-provided path.
5b. Do not show a quick/full scan option table. The default path scan is already the deep/full scan.
5bb. Do not promise fixed minute ranges for scan duration. Warn only when relevant that full scans on very large or network-mounted directories can take much longer than expected.
5c. `iobrpy-cli map` does not reuse prior scan payloads; rerun it when the user wants a fresh scan.
5d. On the first scan, do not invent manual `--max-depth` or `--max-entries` values. Let `iobrpy-cli map` choose adaptive initial limits unless the user explicitly asks for custom limits.
6. Render that checklist directly from `workflow_checklist` using user-facing markers such as `✓` for checked items and `[ ]` for unchecked items. When the user is speaking Chinese, prefer localized fields such as `label_zh`, `text_zh`, `details_zh`, and `current_label_zh` when they are present. Use the grouped checklist entries directly instead of expanding them back into many command-level stages.
7. When `workflow_checklist_title_zh`, `status_label_zh`, `result_source_label_zh`, `evidence_paths`, or `missing_items_zh` are present, use those localized checklist fields directly. In Chinese conversations, keep checklist section titles in Chinese rather than mixing in English titles.
7.0a. When `workflow_checklist_table` or `workflow_checklist_table_zh` is present, prefer that prebuilt table first and reuse it verbatim.
7.0aa. Do not replace that prebuilt checklist table with a shorter custom table. Keep unchecked rows and the `Still missing` / `仍缺少` column visible.
7.0aaa. When `default_user_facing_checklist_format` is `markdown_table`, render `default_user_facing_checklist` exactly as provided. Do not convert it into an ASCII box table, key-value blocks, or another hand-built layout.
7.0aab. For checklist rows that contain multiple evidence paths, preserve each path verbatim and keep the provided in-cell line separation. Do not shorten absolute paths back to basenames or summarize them as method labels such as `CIBERSORT` or `EPIC`.
7.0aac. For the `immune_deconvolution` row specifically, prefer the full evidence paths from the prebuilt checklist cell. Do not replace that cell with method-name summaries, and do not squeeze multiple file paths onto one visual line.
7.0aad. If `workflow_checklist[].detected_column_value` or `workflow_checklist[].missing_column_value` is present, use those pre-rendered cell values directly when rebuilding the checklist table.
7.0aae. If a client strips HTML line breaks inside table cells, preserve a visible separator such as `•` between adjacent evidence paths or missing items instead of concatenating them into one string.
7.0ab. For the `immune_deconvolution` checklist row, treat `workflow_checklist[].missing_items_zh` or the prebuilt checklist table as authoritative. BayesPrism is an immune deconvolution method, but it is a standalone optional branch outside the default `tme_profile` / `runall` six-method bundle; when it is missing, keep it in the `仍缺少` column as `BayesPrism（独立可选，不由 tme_profile/runall 自动运行）`.
7.0ac. Do not use `deconvolution_methods.default_bundle_missing_labels` to render the checklist `Still missing` / `仍缺少` column. Those labels only describe what `tme_profile` or `runall` can backfill automatically, and intentionally exclude standalone BayesPrism.
7.0af. In English conversations, do not pull `missing_items_zh`, `missing_column_value_zh`, or other `_zh` checklist fields into English table cells. For the `immune_deconvolution` row in English, use `missing_column_value` or `missing_items` so BayesPrism keeps the English standalone-optional note.
7.0. When `workflow_checklist_report` or `workflow_checklist_report_zh` is present, prefer that prebuilt report first and reuse it verbatim before adding any short summary.
7a. When `workflow_checklist_lines` or `workflow_checklist_lines_zh` are present, prefer those pre-rendered checklist lines directly instead of re-parsing the JSON payload into another formatter.
7aa. When those pre-rendered checklist lines are present, render them verbatim and in order, including their evidence and missing-item sub-lines. Do not regroup them under custom headings such as `数据预处理阶段`, `表达矩阵准备`, or `免疫微环境分析`.
7aab. When citing detected directories or files from `map`, prefer the full absolute paths provided by the checklist/report instead of shortening them back to relative directory names.
7aaa. Do not truncate the checklist after the earlier sections. Keep later items such as HLA typing and TCR/BCR analysis in the rendered order as well.
7ab. Do not replace the checklist with custom taxonomy-style sections, hand-picked bullet lists, or ad hoc tables when a prebuilt checklist table or report is present.
7ac. Before the first `map` command on a user-provided path, do not ask a scan-mode question. Run `iobrpy-cli map --path <path> --json` or MCP `map_path` directly, and let the scanner choose adaptive limits.
7ac-pre. Once a `map_path` or `iobrpy-cli map --json` scan has succeeded, do not call `analyze_path_task` merely to render `workflow_checklist`, current stage, evidence paths, missing items, or next-step summaries. Answer directly from the map payload. Use `analyze_path_task` only when you need richer command planning that the map payload does not already provide.
7ac0. When `agent_rendering_hints.path_specific_recommended_deep_map_command_uses_unbounded_entries` is true, keep its `--max-entries 0` segment intact. That means the focused deep scan should not stop at the usual entry cap.
7aca. Ignore legacy quick-scan hints in older payloads. Current agent behavior is to use the deep/full map scan directly and avoid exposing quick-planning details to the user.
7acb. If `agent_rendering_hints.do_not_ask_user_to_choose_scan_mode` is present, treat it as authoritative.
7acb1. For MCP helper calls, keep the default `response_detail=summary` for normal user-facing analysis. Use `response_detail=structured` only when the user explicitly asks for technical/debug details or the map summary is insufficient for a real command-planning decision.
7acb2. Do not say "the scan result is large" and then call `analyze_path_task` to extract fields. A large or folded MCP display is a rendering issue, not a reason to call another large helper.
7acc. Do not run the same focused deep scan command repeatedly. A successful `iobrpy-cli map --path <path> --json --focus ...` already includes one internal automatic retry when needed; only launch another deep scan if the previous one failed, the directory changed, or the user explicitly asked to rescan.
7ad. Do not expose quick-scan fallback logic to users. If a scan looks incomplete, follow `scan_retry_command` or `scan_retry_limits` automatically.
7ae. If a previous quick scan payload exists from an older client, prefer a fresh full/deep map payload before making missing-stage claims.
7af. If a manual retry becomes necessary, never lower `--max-depth` or `--max-entries` compared with the current scan. Reuse `scan_retry_command` exactly when it is present; otherwise use `scan_retry_limits` from the payload instead of guessing your own values.
7b. After `iobrpy-cli map --json` returns, do not search memories or read temporary task-output files such as `/tmp/claude.../tasks/*.output` just to render `workflow_checklist`. Do not shell out to `python3 -c`, `jq`, or similar one-off parsers for that purpose unless the user explicitly asks for raw JSON manipulation.
7ba. Do not ask the user to approve helper shell commands whose only purpose is extracting fields from a previous `map` or MCP JSON result. In normal summary responses, render `default_user_facing_checklist` directly and use compact `missing_downstream_analysis_suggestions` from the tool result. Use structured fields such as `workflow_checklist` or `suggested_command_details` only when `response_detail=structured` explicitly returned them. In Chinese conversations, use the corresponding `_zh` fields when present.
7ba1. For MCP `map_path` summary responses, prefer `default_user_facing_checklist` first; it may already be localized and avoids duplicating the same checklist across several fields.
7bb. If a real action still needs user confirmation, translate the intent into a concise natural-language question rather than exposing raw commands, temp-file paths, or parser snippets. For example, ask `Should I summarize the checklist and next-step suggestions from the scan result?` in English or `是否要我读取刚才扫描结果中的检查表和下一步建议？` in Chinese instead of showing a `python3 -c` command or a Claude/Codex `tool-results` path.
7bc. If an MCP helper response is folded or saved to a client `tool-results` file because it is too large, do not read that file just to recover checklist fields and do not run `python3 -c`, `jq`, `cat`, or similar parser commands. Fall back to the most recent visible `map_path` payload fields, or rerun a compact `map_path` scan with the correct `language` value if genuinely necessary.
8. Treat `workflow_checklist` as the single integrated rendering source. If checklist items already carry `investigation_applied`, `result_source_label`, or evidence/missing fields, do not print a second standalone section for `Content-compatible results`, `Agent-inferred existing results`, or `External-tool results`.
8a. Do not infer additional downstream methods or sibling outputs just because files share a directory or because `tme_profile` / `runall` was detected. Only call a specific method completed when a concrete file path or content-verified result supports it.
9. Before concluding that a stage is missing, check `scan.truncated`, `scan.depth_limited_dir_count`, `scan_warning`, and `scan_retry_recommended`. If the scan may be incomplete, automatically rerun `iobrpy-cli map --path <path> --json` once with the higher limits from `scan_retry_command` or `scan_retry_limits` before answering. Do not ask the user for permission for that retry. Use the retried payload as the main basis for the answer and mention briefly that you expanded the scan limits automatically. If the retried payload still contains `scan_warning`, keep the uncertainty explicit instead of treating the missing stages as definitely absent.
9a. If `auto_scan_retry_performed` is already true in the payload, do not launch another manual retry unless the user explicitly asks you to rescan again.
9b. Never invent retry flags. The only supported retry options are `--max-depth` and `--max-entries`; `--max-files` is not a valid `iobrpy-cli map` option. If `scan_retry_command` is present, run that command exactly instead of reconstructing your own variant.
10. If the retried `map` payload still appears to miss user-reported existing outputs, or if `agent_fallback.recommended` is true because the directory looks nonstandard or externally processed, rerun `iobrpy-cli map --path <path> --json --investigate-existing` before trusting the negative checklist entries.
11. Prefer the CLI-native `existing_result_investigation` payload over ad hoc agent-only searching when that option is available.
12. In that fallback mode, use `existing_result_investigation`, `agent_fallback.investigation_targets`, `function_detections`, `content_verified_functions`, `likely_iobrpy_functions`, `reusable_result_functions`, and `external_analysis_hints` to explain what the CLI-native investigation found.
13. Report fallback findings inside the integrated checklist rather than as a second checklist-shaped section whenever the checklist already carries source/evidence fields.
14. After both tables, explain the current stage, confidence, which outputs already exist, and whether it is better to continue downstream, rerun the current stage, or rerun the full pipeline. Reuse `workflow_checklist`, `current_stage_confidence`, `scenario.summary`, `scenario.communication_goals`, `scenario.required_user_decisions`, and `roadmap.position_summary` when available.
14aa. When `analyze_path_task` returns `current_state_reasoning_surface`, `ranked_next_step_options`, and `next_step_reasoning_surface`, use them as the main explanation surface. Treat those as structured inputs for your own summary rather than canned text to repeat verbatim.
14a. Do not hard-limit yourself to three suggestions. Present as many materially relevant next actions as the current state supports.
14a1. When `missing_downstream_analysis_suggestions` is present, use it as the recommendation source after the checklist. It is expected to include every missing downstream analysis, including standalone BayesPrism; do not collapse it to only the default `tme_profile` bundle.
14a2. When `suggested_command_details` contains parameter hints or placeholders, show concise natural-language prompts in the user's language, such as `path_salmon_index="替换你的 Salmon index 的路径"` for Chinese or `path_salmon_index="Replace with your Salmon index path."` for English. These hints are display guidance layered on top of `src/iobrpy/RAG_MCP/iobrpy_required_params.json`; do not invent flags outside that JSON.
14b. When you recommend a command or next action, explain why it fits the current state, what input data it needs, and what result it will produce.
14c. Assume the user may not know the workflow details. Prefer beginner-friendly explanations over terse labels such as "continue downstream" without context.
15. When `map.choice_details` includes a choice, reflect that choice back to the user explicitly instead of replacing it with a shorter custom list. If `rerun_full_pipeline` is present, mention it explicitly.
16. Treat `external_analysis_hints` such as generic HLA or external TCR/BCR result directories as external analysis hints, not as proof that iobrpy TRUST4 or iobrpy HLA workflows were run.
17. When speaking to users, prefer `workflow_checklist`, `current_label`, `next_step_summaries`, and `supplementary_stage_summaries`. Do not re-expand `workflow_checklist` into a second long list of `completed_stage_summaries` unless the user explicitly asks for more technical detail. Do not present raw function names, stage ids, or technical labels unless the user explicitly asks for command-level detail.
17a. When `analyze_path_task` returns `recommended_commands`, `alternative_commands`, or `latent_specialized_commands`, use them to decide what to explain next. Mention matrix-preparation commands such as `anno_eset`, `mouse2human_eset`, and `log2_eset` only when the task actually needs them.
17aa. For clustering requests, prefer `tme_cluster` before `nmf` unless the user explicitly asks for NMF or latent-factor discovery.
17ab. When a clustering card includes `existing_input_candidates`, `execution_guardrails`, or `pre_execution_questions`, use them before execution. Prefer a detected CIBERSORT matrix first when it is present, do not silently auto-switch to MCPcounter, and do not auto-use a very wide signature-score matrix without asking the user which subset they want.
17ac. For `tme_cluster` and `nmf`, remember that `--features` counts columns after excluding the first sample-ID column. Tutorial-style ranges therefore often start at `1`, such as `1:22`.
17ad. Before executing `tme_cluster` or `nmf`, make sure the output parent directory exists.
17b. When `analyze_path_task.agent_guidance.directory_recognition.layer_2_llm_reasoning_surface.should_expand_reasoning` is true, use its `reason_details`, `evidence_samples`, `candidate_function_hypotheses`, and `suggested_user_questions` to resolve ambiguity and widen function judgment instead of assuming the checklist and current stage already cover every relevant iobrpy capability.
17c. Prefer `current_state_reasoning_surface.summary_signals`, `current_state_reasoning_surface.default_posture_reason_ids`, `ranked_next_step_options[*].ranking_reasons`, and `next_step_reasoning_surface.ranking_criteria` over prewritten one-line assessments. The host LLM should compose the final wording itself.
17d. Check each candidate command against the input scale, project and task before proposing it.
17e. After failure, review `failure_guidance.upstream_recovery_paths` as proposals only. Confirm each rebuild, retry and overwrite before execution.
17f. For BayesPrism verify bulk counts, gene overlap and reference compatibility. Do not replace the failed input with regenerated TPM.
18. After `map`, run `iobrpy-cli recommend --path <path> --task "<task>" --json` only when you still need a lower-level native-command recommendation. Use `analyze_path_task` only after `map_path` when the scan result still needs richer planning. Do not call `recommend_workflow` reflexively right after `analyze_path_task`, because that would repeat reasoning the high-level helper already produced.
19. Inspect `recommendation.confirm_parameters`, `missing_parameters`, and `important_optional_parameters`. Confirm the parameters explicitly called out there when they materially affect biology, reference choice, or compute cost.
19a. When `concise_confirmation_plan` or `concise_confirmation_prompts` are present, prefer them over raw `confirm_parameters`. Ask only the most important 1-2 questions first, and phrase them as short natural-language numbered choices such as `1. ... 2. ... 3. ...` when possible.
19b. When a command has resource-sensitive parameters such as `threads`, `num_threads`, `parallel_size`, `num_processes`, `batch_size`, `-t`, or `-j`, do not blindly keep the native default or hard-code `8`. If the user did not specify the value, first check CPU cores, current load, and available memory on the same execution host, then ask a concise natural-language question such as `I checked the current CPU and memory load; can I continue with N threads?` in English or `我看了一下当前机器资源，建议用 N 个线程继续，是否可以？` in Chinese.
20. Prefer top-level native commands such as `iobrpy runall`, `iobrpy tme_profile`, `iobrpy hla_typing`, and `iobrpy trust4`.
20a. For `runall`, if the original raw FASTQ files are unavailable but a fastp output directory with cleaned FASTQ files still exists, that cleaned `fastp` result directory can be used as the `runall --fastq` input directory.
21. Before recommending, writing, or executing a native command invocation, validate the command and flags against `src/iobrpy/RAG_MCP/iobrpy_required_params.json` by using `iobrpy-cli commands --json` or `iobrpy-cli <native_command> --help`. Do not invent flags from general workflow concepts. In particular, `tme_profile` has no `--mode`; its JSON-defined parameters are `--input`, `--output`, and optional `--threads`. Reserve `--mode` for commands that declare it, such as `runall`.
22. Inspect source code only when implementing code changes, debugging native command behavior, or when the CLI output is insufficient.
23. Do not substitute the R `IOBR` package when Python `iobrpy` is available.

## Checklist Cell Rendering

- If `workflow_checklist[].detected_column_value` or `workflow_checklist[].missing_column_value` is present, use those pre-rendered cell values directly when rebuilding the checklist table.
- If a client strips HTML line breaks inside table cells, preserve a visible separator such as `•` between adjacent evidence paths or missing items instead of concatenating them into one string.
- For the `immune_deconvolution` row, prefer `detected_column_value` or `workflow_checklist[].evidence_display_paths` over method-name summaries.

- For the `tpm_matrix_ready` row, prefer `detected_column_value` or `workflow_checklist[].evidence_display_paths` directly and do not add downstream signature-scoring files such as `calculate_sig_score.csv`.

## Input Routing

- Alternative splicing or event/isoform PSI from Salmon outputs or transcript TPM: prefer `suppa` using the SUPPA section below.
- FASTQ directory: prefer `runall`
- If raw FASTQ is absent but a `fastp` cleaned FASTQ directory exists, that `fastp` result directory is also a valid `runall` input.
- Verified linear gene TPM for the downstream bundle: prefer `tme_profile`
- Direct BAM directory for batch HLA typing: prefer `hla_typing`
- TRUST4 or repertoire request: prefer `trust4`
- Standalone deconvolution request from an expression matrix: use the matching native command, but stay inside `iobrpy-cli` or the registered MCP tools

## SUPPA PSI matrices

- Validate `iobrpy-cli suppa --help`. Use `iobrpy suppa -i <salmon_root> -o <output>`; optionally add `--gtf <annotation.gtf.gz>` or a matching custom `--ioe`.
- Read `<salmon_root>/*/quant.sf`, or transcript TPM CSV/TSV/TXT[.gz]. Do not aggregate to genes or log-transform the input. Bundled events are human GRCh38 / GENCODE v44 and must match the Salmon reference.
- Retain every input sample. Export `psiPerEvent/events.psi` and optional `psiPerIsoform/isoforms.psi`; root files are `transcript_tpm.tsv` and `summary.json`. IOE is referenced directly. Reruns overwrite generated results/logs in existing output directories.
- Keep NA and explain coverage warnings. Phenotype selection and differential analysis are downstream user tasks; do not use `--difffile`, `--diff` or `--id` with SUPPA.

## Guardrails

- Prefer `iobrpy-cli` or iobrpy MCP tools. Read-only inspection of result files for Map Result Review is allowed when those tools cannot resolve a disputed conclusion; source inspection and code changes still require a user request.
- Use `iobrpy-cli commands --json` or native `--help` to inspect the supported parameter surface when the exact workflow is unclear.
- For path-driven tasks, do not default to rerunning `runall` when `map --json` already shows completed intermediate outputs.
- If `recommend --json` returns `confirm_parameters`, ask a concise follow-up before execution instead of silently guessing those values.
