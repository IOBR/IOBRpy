# Study-Design Review Before Analysis

Apply this review to new sample clustering (including NMF subtype discovery) and to
new statistical inference such as differential analysis, association or survival models,
and tests using cluster labels. It precedes fitting or testing, including tests added to
figures. Read-only interpretation and descriptive summaries may proceed directly.

## Verify The Metadata And Analysis Units

- Identify the sample-level metadata and join key. Use a reproducible sample-ID join.
  Check duplicate IDs, unintended many-to-many matches, missing fields and unmatched
  samples. Report exclusions and the resulting analysis cohort. Never infer biological
  groups from filenames or assume unique sample IDs mean independent subjects.
- Report observations and independent biological units overall and per group where
  applicable, with complete pairs or the repeated-measures structure when relevant.
  Distinguish technical replicates, multiple lesions and time points from independent
  biological replicates. Propose an explicit rule for aggregation, pairing, or modeling
  dependence when needed.
- Verify the biological grouping, reference level, contrasts or endpoints for the question.
  For unsupervised discovery, group labels are optional. Identify phenotype variables meant
  for later annotation and keep them out of clustering features unless the proposed
  analysis explicitly uses them.
- Check relevant covariates and batch variables, their missingness, imbalance and overlap
  across groups, and whether the proposed effect is estimable. Explain the impact of small
  or sparse groups for the chosen procedure. Use effective independent counts and, for
  survival models, observed event counts. Avoid a universal minimum sample-size cutoff.
- For inferential group comparisons, assess power for a prespecified meaningful effect or
  estimate the minimum detectable effect at a stated target power when defensible inputs
  are available. Base it on the effective design, variance or event assumptions, and
  planned error threshold. Show the assumptions and state what is missing when power cannot
  be estimated. For completed comparisons, use effect estimates and confidence intervals
  to explain precision.
  Calculations based on the observed effect give no independent measure of power.
  [Hoenig and Heisey on observed power](https://doi.org/10.1198/000313001300339897)

## Present The Review And Confirm The Plan

Before running the analysis, summarize the verified metadata source and mapping, included
samples and independent units, groups or endpoints, repeats and covariates, and material
unknowns. Explain whether the design supports the requested claim and propose the cohort,
unit, and method. For clustering include the feature family, treatment of repeated units,
and relevant batch checks. For inference include the contrast or estimand, test or model,
and adjustment plan, including multiplicity when applicable. Ask the user to confirm or
correct the reviewed design and wait for explicit confirmation. Record the confirmed plan
with the analysis. Reconfirm material changes to the cohort, unit, features, contrast,
or model. Carry an unchanged confirmed plan forward across skill handoffs.

- If a missing join, unknown independence, insufficient replication, or confounding makes
  the intended analysis unsupported, request the specific missing information or propose
  a defensible revised scope. Confirmation alone cannot make an unsupported analysis valid.
- Exploratory clustering may proceed with explicit confirmation when the sample unit and
  replicate handling can be established and missing group or covariate annotations only
  limit interpretation. State those limits and avoid phenotype or batch-adjusted claims
  that require the missing fields.
- Treat differences in features used to define clusters on the same data as descriptive
  cluster characterization. For confirmatory inference, use independent validation or a
  method that accounts for the selection procedure.
