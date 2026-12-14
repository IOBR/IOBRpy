# Workflow Wrapper Interpretation

Wrapper interpretation combines stage completeness, data provenance, and the semantics of
every concrete child output. Never replace child-result interpretation with a single
pipeline-level summary.

## `runall`

The expected branch depends on mode:

- Salmon: `fastq_qc -> batch_salmon -> merge_salmon -> prepare_salmon -> log2_eset`.
- STAR: `fastq_qc -> batch_star_count -> merge_star_count -> count2tpm -> log2_eset`.
- Both then continue through signature scoring, the six default TME methods, merged TME
  output, ligand-receptor scoring, and TRUST4.

Interpretation checklist:

- Identify the selected branch, index/reference, expected samples, and exact completed,
  partial, failed, skipped, or resumed stages.
- Require concrete files for each stage; do not infer full completion from the root directory
  or a final-stage file.
- Current `runall` routes linear TPM from `03-tpm/prepare_salmon.csv` or
  `03-tpm/count2tpm.csv` to CIBERSORT, quanTIseq, EPIC and `LR_cal`.
  LR scoring applies its own log transform once. EPIC receives linear input.
- The separate `03-tpm/tpm_matrix.csv` holds `log2(TPM + 1)` for signature scoring,
  IPS, ESTIMATE and MCPcounter. Do not log it again or use it as linear TPM.
- Check actual arguments, version, sample IDs and input range for historical or resumed
  runs. CIBERSORT and quanTIseq can exponentiate a low-valued linear matrix if its
  maximum is below 50. Inspect that heuristic before interpreting affected results.
- The wrapper enables quanTIseq `--tumor` and `--scale_mrna` by default. CIBERSORT
  quantile normalization and quanTIseq array mode are opt-in via `--QN True` and `--arrays`.
  Check the recorded flags for historical runs.
- Trace row/sample loss and transformations through QC, quantification, merge, identifier
  handling, log transformation, and downstream analyses.
- Interpret each detected signature, TME, LR, and repertoire result with its domain guide.
- State whether missing outputs reflect an intentional branch, optional standalone method,
  failed child stage, or incomplete evidence. BayesPrism and clustering are not implied by
  the default wrapper.

## `tme_profile`

Expected components are:

- `01-signatures/`: `calculate_sig_score`;
- `02-tme/`: CIBERSORT, IPS, ESTIMATE, MCPcounter, quanTIseq, EPIC, and merged output;
- `03-LR_cal/`: ligand-receptor scores.

Interpretation checklist:

- Confirm that the input was a gene-by-sample TPM-like matrix on the scale required by the
  child methods. The intended input is linear TPM; already logged input creates inconsistent
  child transformations, especially for EPIC and `LR_cal`.
- `tme_profile` computes its own temporary `log2(TPM + 1)` matrix for ESTIMATE and
  MCPcounter. It passes the original linear input to IPS, signature scoring, CIBERSORT,
  quanTIseq, EPIC and `LR_cal`. Check the actual wrapper before comparing runs.
- The wrapper enables quanTIseq tumor-gene removal and mRNA scaling by default. CIBERSORT
  quantile normalization and quanTIseq array mode are opt-in via `--QN True` and `--arrays`.
- Audit expected versus observed samples and features for each child table.
- Interpret every produced method separately, then synthesize concordance, disagreement,
  missingness, residual compartments, and fit/uncertainty fields.
- `deconvo_merged.csv` is an outer join, not an independent algorithm or a validated composite
  immune score.
- The wrapper does not include BayesPrism, `tme_cluster`, or `nmf` by default. Do not imply
  those analyses ran without their own output evidence.
