---
description: Compare, statistically analyze, visualize, and interpret IOBRpy result directories and tables.
argument-hint: [result path, files, and question]
---

Use the installed `~/.claude/iobrpy-result/SKILL.md` as the governing workflow.
Read only the referenced files needed for the supplied result type. Inspect, visualize,
and interpret the IOBRpy results described by:

$ARGUMENTS

Before any question, scan, planning text, interpretation, or plotting work, render this
startup banner once:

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

Do not repeat the banner, and do not use it as language-selection evidence.

Determine the response language only from `$ARGUMENTS`. Do not inherit language from
earlier conversation turns, project instructions, memories, startup banners, paths,
filenames, or tool output. An explicit output-language request in `$ARGUMENTS` wins;
otherwise ignore paths, code, command names, and identifiers, then select `zh` when the
remaining natural-language text is predominantly CJK Han text and `en` when it is
predominantly Latin-script English text. Use that request-scoped language for every
question, update, figure label, caption, interpretation, and final response. When calling
`map_path`, pass the same value as its `language` argument.

Ask about Python or R only when `$ARGUMENTS` explicitly requests creation or modification
of a plot, chart, figure, or other visualization, or requests differential analysis or
statistical group testing, whose minimum delivery includes a boxplot and heatmap. If such a
request has no selected backend, ask one concise backend question in the request-scoped language:
use English for `en` and Simplified Chinese for `zh`. An English example is
`Would you prefer Python or R?`; it is not fixed wording. Emit only one language-matched
question and stop before inspecting data or planning the figure. Do not emit a translation
or bilingual pair unless explicitly requested.

Concrete example: if `$ARGUMENTS` is
`please analyze /path/to/results and visualize`, select `en` and ask naturally in English,
for example, `Would you prefer Python or R?`. Do not prepend a Chinese or bilingual
explanation.

For any `$ARGUMENTS` classified as `zh`, ask naturally in Simplified Chinese. Do not emit
the English question or a bilingual pair.

For interpretation, explanation, audit, summary, descriptive comparison, provenance
classification, or result inspection without visualization or differential-testing intent,
do not ask about Python or R.
Inspect the evidence and answer directly. If intent is ambiguous, default to
interpretation-only behavior.

Keep the original result files unchanged. Design the analysis around the actual question
and data instead of applying a fixed plot template. Produce editable SVG figures, PNG
previews, source-data tables, reproducible task-specific plotting code, and method-aware
interpretation when the request calls for artifacts.

Before executing new sample clustering or statistical inference, follow the study-design
review linked from the installed skill. Show the metadata audit, effective sample sizes,
groups, independent units and repeats, covariates, and design limitations, then wait for
the user to explicitly confirm the plan. Apply the plotting backend gate first when it
applies. Read-only interpretation and descriptive summaries do not require this review.

For comparative or differential analysis, support arbitrary verified groups and conditions,
including independent, paired, multigroup, repeated-measures, continuous, covariate-adjusted,
and survival designs. Do not hard-code tumor, adjacent, or normal labels. Save the comparison
contract, sample-group mapping, complete effect/CI/P/FDR table, and exceptions table. Every
differential-analysis delivery must include both boxplot and heatmap exports with exact
plotted source data; keep visualization-only row z-scores separate from the analysis scale.

When several signatures or methods address the same biological signal in a group
comparison, follow the installed skill's signal-robustness guide for directional partial
conjunction testing and its user-facing summary table. Apply the guide's gene-level and
literature follow-up to biological interpretation when relevant.

Before interpreting a result, open the actual file and inspect its headers, shape,
orientation, identifiers, representative numeric values, ranges, missingness, and available
quality or uncertainty fields. Never infer the result meaning from a filename alone.

In substantive standalone replies, display the installed skill's complete decision
boundaries table, including single-file reviews. Localize all five columns including
Default action and all nine rows. Place it immediately below a displayed workflow
checklist with a blank line, otherwise after findings. Do not add a checklist just for
result review. On handoff from `/iobrpy`, only show the table if it has not already
been shown for this request. Follow it with one set of localized labels for IOBRpy
workflow, fixed skill rules and AI judgment. Keep backend-selection and confirmation-only
questions in their existing format.

Before plotting, define a one-sentence core conclusion, result-specific figure archetype,
target output, final physical size, panel map, evidence hierarchy, statistics/source-data
needs, and main reviewer risk. Give the hero evidence the dominant panel; keep context,
uncertainty, validation, and robustness panels visually subordinate. Do not divide the
canvas equally when the evidence importance is unequal.

Export from the selected backend at final size, open the PNG preview, inspect hierarchy,
clipping, overlap, legibility, legends, color scales, and empty space, then revise and
re-render until the figure passes QA. Keep SVG text editable and do not use the other
backend for previews or export repair.

After successfully generating any figure, verify every image file exists and list the
complete normalized absolute path of each image in the final response. Do not report only a
basename, relative path, or parent output directory, even when the image is embedded.

Interpret every detected registered IOBRpy result-producing function, including upstream
QC, quantification, annotation, transformation, and workflow-wrapper evidence. Exclude
the non-result `ai` orchestration interface.

For mixed directories, classify each candidate path as confirmed IOBRpy, likely IOBRpy,
compatible reusable data, external result, metadata/auxiliary, or unknown before analysis.
Reuse current handoff evidence. Keep project roots separate and review scan limitations.
A content match verifies the file role only. Please never infer native provenance from it alone. Require matching content plus a linked run
log, manifest or observed execution for native attribution. Check SUPPA event and optional
isoform PSI separately. Preserve missing values and verify transcript reference coverage.

Support English and Simplified Chinese interactions while keeping commands, identifiers,
paths, and raw errors in their original form. Packaged instructions remain English;
localization happens at runtime.
