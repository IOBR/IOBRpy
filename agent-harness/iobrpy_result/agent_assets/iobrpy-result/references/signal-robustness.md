# Robustness Across Biological Indicators

Use this workflow for two-group and multigroup comparisons that interpret the same
biological signal through multiple available signatures, marker scores, or estimation
methods. It applies to any cell population, pathway, or other well-defined biological
target. Use verified existing evidence for read-only requests. New tests and sensitivity
analyses follow the [study-design review](study-design-review.md).

## Align The Signal And Contrast

1. Define the biological target and measurement scope, exact contrast and direction, and
   eligible indicators before examining group effects. For existing results, establish how
   the indicators and direction were selected. Inspect all eligible indicators,
   including weak, inconclusive, and opposite results.
2. Verify what each indicator measures from its method, reference, gene set, or documented
   output. Match the biological scope before combining evidence. For example, a broad
   lineage proxy and its subtype, or a cell-state signature and an estimated cell
   fraction, can provide complementary context outside the evidence count for the target.
   Different scales and fraction denominators can support a qualified directional
   comparison when they address the same biological question. Keep each effect on its
   own scale. [Cell-type quantification benchmark](https://pmc.ncbi.nlm.nih.gov/articles/PMC6612828/)
3. Align the group labels, sample IDs, analysis units, and covariate handling. Use the same
   estimand and comparable units across indicators. Report per-group independent counts,
   complete pairs when applicable, and differences in sample coverage. A matched-cohort
   sensitivity check can clarify whether disagreement tracks changes in sample coverage.
   For three or more groups, assess each relevant contrast separately. An overall group
   test establishes neither the direction nor the particular groups that differ. A claim
   that A is higher than all other groups requires support for each specified A-versus-other
   contrast.
4. Assess dependence using the effective genes, score derivation, and reference or training
   source when available. Deduplicate copied or aliased scores. Group sets driven by
   substantially the same markers and alternate algorithms applied to the same set into
   one evidence family. Keep individual variants visible as sensitivity evidence. Explain
   why separately counted families add distinct support and flag unknown overlap or shared
   references. Count distinct families toward the strongest status only when their
   non-redundancy can be justified. Shared samples and expression data limit the
   conclusion to within-cohort corroboration.

## Test Support From At Least Two Evidence Families

For a confirmed group comparison, use the directional Bonferroni partial conjunction test
to assess whether at least two eligible evidence families have effects in the specified
direction. The null allows fewer than two to have such an effect. This version allows
arbitrary dependence between valid component P values, as can occur when scores share
samples. [Benjamini and Heller, 2008, equation 3](https://doi.org/10.1111/j.1541-0420.2007.00984.x)

1. Fix one representative per family based on biological relevance and data quality
   before inspecting effects. Record the exact contrast, the planned direction or both
   directions, the significance threshold, and the correction family in the confirmed
   analysis plan. Reuse verified existing tests only when their selection and testing
   scheme supports the planned inference. Keep findings selected after inspecting effects
   descriptive until an independent or selection-adjusted analysis supports them.
2. For each representative, use the raw one-sided P value for the specified direction
   from a model that respects the sample design. Use its no-effect value, such as zero
   for a difference or one for a ratio, unless the plan sets a minimum meaningful effect
   on that indicator's scale. Require at least two valid component P values. If an
   additional planned representative is untestable, retain it in the planned count and
   assign 1 for the calculation only. Show it as untested with the reason. Preserve weak
   and opposite estimates in the set.
3. Let `m` be the number of planned families and `p_(2)` the second-smallest component P
   value. Compute `p_PC = min(1, (m - 1) * p_(2))`. For three families with directional
   P values of `0.001`, `0.020`, and `0.400`, the joint P value is `0.040`. If only the
   smallest value remains low and the second rises to `0.200`, the joint P value is
   `0.400`.
4. When testing multiple signals, contrasts, or directions, correct the joint P values
   across that full planned family. Include both directions when the direction was not
   prespecified. Keep unavailable planned tests in the correction family using a value
   of 1 for adjustment only. When dependence across claims is unspecified, default to
   Holm for family-wise error control or use Benjamini-Yekutieli if the plan targets FDR.
   Report the correction and threshold. Keep per-indicator adjusted values with the
   indicator results. [Holm, 1979](https://doi.org/10.2307/4615733) [Benjamini and Yekutieli, 2001](https://doi.org/10.1214/aos/1013699998)

Use an explicit untested status when the existing results lack valid directional inputs or
the comparison has too few eligible families. A passing joint test supports the count of
families with directional effects in the specified contrast. A claim about a named family
needs its own statistical evidence. Treat the joint result as within-cohort evidence.

## Assign A Robustness Status

Use these project defaults for each signal and exact contrast. Describe which estimates
point in each direction, how precisely they were estimated, and any disagreement within a
family. Report biological magnitude alongside joint statistical support, including effects
too small to support the proposed biological interpretation.

| Status | Evidence required |
|---|---|
| Relatively robust within this cohort | The partial conjunction test reaches the planned threshold after applicable correction. The estimates support the proposed biological interpretation, credible directions agree, and the conclusion holds after addressing material sensitivity concerns. |
| Directionally consistent, limited evidence | Comparable indicators point in the same direction, with limited or unavailable joint statistical support, limited precision or non-redundancy, or unresolved sensitivity concerns. Use this status for direction-only descriptive evidence when applicable. |
| Mixed or sensitive | Eligible estimates credibly support opposing directions, or a relevant sensitivity check reverses the direction or materially undermines the effect. State what drives the conflict. |
| Insufficient evidence to assess | Fewer than two eligible indicators are available, or the estimates provide too little directional information to support a concordance assessment. Describe any informative single indicator and identify the missing evidence. |

Give credible disagreement or sensitivity precedence over apparent agreement. Treat wide
intervals, untested indicators, and missing values as uncertain. Check the most plausible
dependence on sample coverage, influential units, batch, or relevant covariates when the
data and confirmed design allow. Report a passing joint test alongside any material
disagreement or sensitivity finding.

## Deliver A User-Facing Summary Table

Include a compact Markdown table with one row per reported biological signal and exact
contrast. If testing both directions, show both tests in the row. Include main discordant
or under-supported findings alongside concordant ones.

| Signal and scope | Exact contrast | Direction and valid / planned families | Concordant, opposing, or uncertain indicators | Joint P and adjusted joint P | Robustness status and main limitation |
|---|---|---|---|---|---|

Keep a traceable per-indicator record for each row. Include the method or signature,
source file and field, family membership and overlap rationale, effective group sizes,
direction, effect and interval, raw directional and adjusted individual P values when
available, and sensitivity or exclusion notes. Record the joint correction family,
method, and threshold with the summary. Reuse the comparison statistics table where possible.
For an analysis with file deliverables, save the full summary and link the supporting
statistics. For a text-only request, show the table and the relevant numerical evidence
in the reply. Use the final-reply labels to identify the model's evidence grouping and
interpretation, the verified IOBRpy outputs, and the skill's fixed robustness criteria.

## Gene-Level Follow-Up

When the exact gene sets and matched expression data are available, optionally check the
group shifts of the contributing genes and whether removing shared or influential genes
changes the signal, using the same contrast and respecting its design. Describe same-data
gene checks as follow-up on what drives the score, with independent cohorts or orthogonal
measurements needed for external validation.

## Literature And Novelty Check

After the internal assessment, run a brief targeted literature search when the request
includes biological interpretation or novelty assessment. Start with the priority signal,
matched tissue or disease context, comparator or treatment, and outcome where relevant.
Search for evidence in both directions. Verify the most relevant primary studies and
report the paper's cohort, measurement, contrast, and direction where available. Cite a
verified DOI or PMID, flag possible dataset reuse, and state which differences limit
comparison with the current result.

Summarize whether the exact observation has precedent, may extend a known observation to
a different context, or had no close match in the stated search scope. Record the search
date and key terms. Keep the literature assessment separate from the within-cohort
robustness status. If the search cannot be performed or the evidence is too indirect,
state that limit and leave novelty unresolved.
