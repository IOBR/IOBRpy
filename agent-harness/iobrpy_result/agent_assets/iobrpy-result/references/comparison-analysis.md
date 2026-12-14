# Comparative And Differential Analysis

Use this reference whenever the user asks to compare IOBRpy results across phenotypes,
conditions, tissues, treatments, outcomes, time points, clusters, or any other verified
sample-level variable. Tumor versus adjacent tissue and tumor versus normal are examples,
not hard-coded special cases.

## Contents

- Comparison contract
- Supported designs
- Data preparation
- Statistical output
- Required boxplot
- Required heatmap
- Additional views
- Backend implementation
- Guardrails
- Deliverables and QA

## Comparison Contract

Complete the [study-design review](study-design-review.md) and obtain confirmation before
running tests or fitting inferential models. Use this contract to capture the proposed and
confirmed analysis:

```text
question:
result tables and feature families:
sample ID column:
metadata table and group column:
included levels and reference level:
contrast list:
design: independent | paired | repeated | continuous | covariate-adjusted | survival
pair/subject ID, if applicable:
covariates and batch variables:
analysis scale and visualization-only transform:
feature scope and selection rule:
primary test/model:
effect size and interval:
multiple-testing family and correction:
signal-to-indicator mapping, redundancy rules, and eligible representatives, if applicable:
partial conjunction directions, joint correction family, and threshold, if applicable:
required figures: boxplot + heatmap
```

Never infer biological groups only from filenames or sample-name fragments. If the user
supplies a parsing rule, apply it transparently, emit a sample-to-group mapping, and report
unmatched or ambiguous samples before analysis.

Do not assume all levels should be compared. Use user-specified contrasts when present. If
the user requests a general comparison, propose scientifically meaningful contrasts from
the verified metadata and record the final contrast list. Preserve group labels exactly;
make syntactically safe copies only inside code when a library requires them.

When multiple indicators could support the same biological signal, use
[signal-robustness.md](signal-robustness.md) to plan the directional partial conjunction test
and sensitivity checks before fitting. Deliver its summary table and link it to the
feature-by-contrast statistics, recording the raw one-sided inputs to each joint test.

## Supported Designs

| Design | Typical examples | Preferred analysis |
|---|---|---|
| Two independent groups | tumor vs adjacent, responder vs non-responder, treated vs control | Welch test or Wilcoxon/Mann-Whitney according to scale and assumptions; report a compatible effect size and CI |
| Paired two-group | tumor and adjacent from the same patient, pre/post treatment | Paired model or paired test using verified subject ID; show paired connections |
| More than two independent groups | normal/adjacent/tumor, stage, molecular subtype | Omnibus Welch ANOVA/ANOVA or Kruskal-Wallis, then multiplicity-controlled prespecified or post-hoc contrasts |
| Repeated or nested observations | serial time points, multiple lesions per patient, center/batch nesting | Mixed-effects or repeated-measures model; do not treat observations as independent |
| Continuous phenotype | age, purity, dose, score | Spearman/Pearson as justified or regression; show fitted relation and interval rather than manufacturing groups |
| Covariate-adjusted | group effect adjusted for age, sex, purity, batch | Regression or mixed model with the group contrast as the estimand |
| Survival endpoint | OS/PFS with status and time | Cox model and, only when useful, a clearly defined KM grouping rule |

Do not select a test solely from a normality-test P value. Consider measurement scale,
sample size, outliers, heteroscedasticity, pairing, repeated measures, covariates, and the
estimand. State the reason for the selected model.

## Data Preparation

1. Content-verify every result table and metadata table under the source-classification
   rules before merging.
2. Normalize sample IDs only through an explicit, reversible mapping. Write the mapping and
   all join losses.
3. Build an analysis-ready table at the observation level required by the model. Preserve
   verified subject IDs for paired or repeated observations. Detect duplicate observation
   keys, unintended many-to-many joins, missing groups, and empty levels.
4. Separate feature columns from IDs, labels, fit metrics, P values, uncertainty columns,
   and method diagnostics.
5. Preserve the method's native analysis scale. Use a transformation only when justified
   for that method and model, and document it.
6. For compositional fractions, acknowledge dependence and boundedness. Prefer appropriate
   component-wise, log-ratio, beta/zero-aware, or sensitivity analysis when inference
   depends on composition; do not interpret fractions as independent cell counts.
7. Keep method families separate for raw-magnitude inference. Compare the same feature
   within one method, or compare direction/rank concordance across methods.

## Statistical Output

Create a tidy row-per-feature-per-contrast table containing, where applicable:

- feature, method, contrast, reference level, and tested level;
- group sample sizes and paired-complete sample count;
- raw group summaries on the native scale;
- model/test name, test statistic, degrees of freedom when defined, and raw P value;
- effect estimate with direction, effect-size definition, and confidence interval;
- adjusted P value with correction method and the exact correction family;
- covariates, random effects, transformation, missing-data handling, and convergence/fit
  warnings;
- source result path, metadata path, and analysis-script version.

Adjust across the complete tested feature-by-contrast family unless a smaller family was
prespecified and justified. Do not filter on raw P values before FDR correction. Retain
untested, failed, constant, or insufficient-sample features in an exceptions table with a
reason.

## Required Boxplot

Every differential-analysis delivery must include at least one boxplot figure or boxplot
panel derived from the tested analysis table.

- Show all observations when feasible; use transparent jitter or beeswarm to reveal density.
- Overlay a robust center and spread. Make clear that the box displays distribution while
  the reported model/test supplies inference.
- For paired data, connect verified within-subject observations and base statistics on the
  same complete pairs.
- Facet or paginate top features using a reproducible selection rule. Do not show only
  significant features without saying so.
- Annotate the exact contrast, group `n`, effect size, CI, and adjusted P value when space
  permits. Put the complete statistics in the companion table.
- Keep group colors stable across every panel and figure.
- With R and the IOBR package available, the imported upstream recipe uses `sig_box()` and
  `patchwork::wrap_plots()`. With Python, implement the same evidential content using the
  selected plotting stack; do not call R merely to reproduce styling.

## Required Heatmap

Every differential-analysis delivery must also include at least one heatmap showing the
tested features across samples or the feature-by-contrast effect matrix.

For a sample-level heatmap:

- use features selected by a declared rule such as largest adjusted effects, not by visual
  inspection;
- place features in rows and samples in columns unless another orientation is demonstrably
  clearer;
- annotate group and important covariates above the samples;
- order samples by verified group first and cluster within groups when group comparison is
  the question; use unconstrained clustering only when discovery is the question;
- row-scale only as a visualization transform when useful, label it explicitly, and cap the
  color scale only with a disclosed threshold;
- never run the statistical test on visualization-only z scores unless that scale is the
  explicitly justified analysis scale.

For an effect heatmap:

- encode signed effect estimates, not raw P values;
- annotate or mark FDR support without letting significance symbols replace effect size;
- use a zero-centered diverging scale shared across comparable contrasts;
- leave failed or untested cells visibly missing rather than replacing them with zero.

The imported upstream IOBRskill recipe includes `pheatmap` examples with variables as rows,
samples as columns, row z-scores, and values capped at plus/minus two. Reuse that convention
only when it serves the current question and disclose the transform and cap.

## Additional Views

Boxplot and heatmap are the minimum, not the complete catalog. Add only views that strengthen
the claim:

- effect-size forest or volcano for many tested features;
- composition barplot for true fractions, paired with a more precise effect view;
- correlation heatmap for within-cohort relationships;
- ordination for global separation and batch/confounder inspection;
- forest and KM plots for survival endpoints;
- trajectory, slope, or spaghetti plot for longitudinal data;
- cross-method concordance plot using direction or rank rather than raw magnitudes.

## Backend Implementation

Honor the backend gate in `SKILL.md`.

- R: prefer installed IOBR functions when their semantics match the IOBRpy result, then use
  established R modeling and plotting packages for designs IOBR does not cover. Read
  `iobrskill-statistics-visualization.md` for the copied upstream Phase 4/5 recipe.
- Python: use pandas/scipy/statsmodels or an equivalent validated stack and matplotlib/
  seaborn or an equivalent plotting stack. Reproduce the analysis design and evidence,
  not R-specific calls.
- In both backends, save the task-specific script, package/session versions, exact plotted
  data, statistics table, exceptions table, and sample-group mapping.

## Guardrails

- Do not use the upstream blanket statement that all TME data must be z-score scaled as a
  universal statistical rule. Distinguish method-native analysis values from a disclosed
  visualization-only row z-score.
- Do not convert scores to fractions, fractions to counts, or LR co-expression scores to
  proven interactions.
- Do not pool technical replicates, lesions, time points, or patients without an explicit
  analysis-unit rule.
- Do not ignore pairing, batch, purity, or major covariates when they are part of the design.
- Do not claim a biological group effect from a batch-confounded contrast without showing
  the confounding and limiting the claim.
- Do not report `P < 0.05` alone. Report direction, magnitude, uncertainty, multiplicity,
  and sample size.

## Deliverables And QA

For a completed differential analysis, verify that the export bundle contains:

- comparison contract and sample-to-group mapping;
- analysis-ready joined table or a reproducible join script;
- complete statistics table and exceptions table;
- boxplot export in the requested editable/raster formats;
- heatmap export in the requested editable/raster formats;
- exact plotted source data for both figures;
- task-specific script and environment/package versions;
- concise interpretation separating observations, method-aware meaning, hypotheses, and
  limitations.

Confirm that every displayed feature and annotation traces to the saved source data, every
contrast label matches the statistics table, paired lines use the same subject IDs as the
paired model, and the boxplot and heatmap remain readable at final delivered size.
