<p align="center">
  <a href="#pypi"><img alt="PyPI" src="https://img.shields.io/badge/PyPI-pip%20install-blue"></a>
  <a href="#bioconda"><img alt="Bioconda" src="https://img.shields.io/badge/Conda-bioconda-brightgreen"></a>
  <a href="#docker"><img alt="Docker" src="https://img.shields.io/badge/Docker-pull-2496ED"></a>
</p>

# IOBRpy

**IOBRpy** is a **command-line toolkit** for bulk RNA-seq analysis, including tumor microenvironment (TME) profiling. It combines FASTQ QC, quantification (Salmon or STAR), matrix assembly, signature scoring, immune deconvolution, clustering, and ligand-receptor scoring. It also supports HLA typing, TCR/BCR repertoire analysis, and alternative splicing analysis.

![IOBRpy logo](./IOBRpy.png)

---

## Documentation

For a complete FASTQ-to-TME example, see the [IOBRpy online tutorial](https://iobr.github.io/IOBRpy_book/).

A complete documentation for IOBRpy can be found at https://iobr.github.io/IOBRpy/.

**Preprint:** The preprint of this work is now available on [bioRxiv](https://doi.org/10.64898/2026.07.17.739055).

---

## Installation

IOBRpy can be installed from PyPI, Bioconda, or Docker. Choose one method; you do not need to install all three.

### Quick install

```bash
# Method 1: PyPI
pip install iobrpy

# Method 2: Bioconda
conda install -c conda-forge -c bioconda iobrpy

# Method 3: Docker
docker pull hhn123123/iobrpy:latest
```

### PyPI

<details><summary><strong>Show full PyPI steps</strong></summary>

```bash
# Creating a virtual environment is recommended
conda create -n iobrpy python=3.11 pip -y
conda activate iobrpy
```
```bash
# Update pip
python -m pip install --upgrade pip
```
```bash
# Install iobrpy
pip install iobrpy
```
```bash
# Install fastp, salmon, STAR, MultiQC and samtools
# Recommended: use mamba for faster solves (if available)
mamba install -y -c conda-forge -c bioconda \
  fastp \
  salmon \
  star \
  trust4 \
  samtools=1.21

# If you don't have mamba, use conda instead
conda install -y -c conda-forge -c bioconda \
  fastp \
  salmon \
  star \
  trust4 \
  samtools=1.21
```
</details>

### Bioconda

> **Prerequisite (Conda):** Please install Miniconda or Anaconda first. We recommend [Miniconda](https://docs.anaconda.com/miniconda/).

<details><summary><strong>Show full Bioconda steps</strong></summary>

```bash
# Creating a virtual environment is recommended
conda create -n iobrpy python=3.11 -y
conda activate iobrpy
```
```bash
# Install iobrpy from bioconda via conda-forge + bioconda
# Recommended: use mamba for faster solves (if available)
mamba install -y -c conda-forge -c bioconda iobrpy

# If you don't have mamba, use conda instead
conda install -y -c conda-forge -c bioconda iobrpy
```
</details>

### Docker

<details><summary><strong>Show full Docker steps</strong></summary>

```bash
#Pull the published image:
docker pull hhn123123/iobrpy:latest
```
</details>

---

## AI Agent Setup

IOBRpy can be run directly from the command line, or interactively through an AI coding agent such as Claude Code or Codex. For readers new to agentic workflows, the four components used in this setup are:

- **AI agent**: A general-purpose large-language-model command-line assistant (such as Claude Code or Codex) that can inspect local project directories and run tools from natural-language instructions.
- **AI skills**: A general mechanism supported by coding agents for loading reusable Markdown instruction modules (`SKILL.md` and reference guides) for specialized tasks. IOBRpy provides paired skills containing immuno-oncology workflow rules, parameter constraints, and result-review guidelines.
- **MCP (Model Context Protocol) server**: An open protocol that lets AI agents call external tools through structured interfaces. IOBRpy ships a local Python MCP server (`iobrpy-cli-mcp`) exposing directory scanning, parameter checking, and command-execution helpers.
- **Plugins / slash commands**: Client-specific packaging and command shortcuts supported by tools such as Claude Code and Codex. IOBRpy installs these integrations so you can trigger its paired skills directly via `/iobrpy` and `/iobrpy-result`.

After installing [Claude Code](https://github.com/anthropics/claude-code) and/or [Codex CLI](https://github.com/openai/codex), run one of the commands below once to register the IOBRpy skills, plugins, and MCP server automatically:

```bash
# Claude Code: install `/iobrpy`, `/iobrpy-result`, and MCP registration
iobrpy-cli agent install --client claude-code

# Codex: install both skills, both plugins, and MCP registration
iobrpy-cli agent install --client codex

# Configure every supported client in one pass
iobrpy-cli agent install --client all

# Inspect what is already installed without changing anything
iobrpy-cli agent status
```

After installing the Claude Code/Codex integration, restart Claude Code/Codex once so the slash-command list refreshes.

---

## Agent Entry Points

IOBRpy provides two agent entrypoints:

- `/iobrpy` helps you inspect input data, choose the right IOBRpy workflow, and prepare or run commands.
- `/iobrpy-result` is for finished outputs. It helps summarize, audit, interpret, compare, and visualize IOBRpy result directories or result tables.

In short, use `/iobrpy` before or during analysis, and use `/iobrpy-result` after results have been generated. You only need to specify `/iobrpy` (or `/iobrpy-result`) explicitly once to activate that skill in a conversation; subsequent follow-up prompts in the same session can be written in plain natural language without repeating the slash command.

Examples:

```text
/iobrpy please scan path/to/your/target/directory
/iobrpy-result visualize and interpret path/to/iobrpy/result/directory
```

---

## Features

**End-to-End Pipeline Runner**
- `runall` — A single command that wires the full Salmon or STAR pipeline end-to-end and writes the standardized layout:
  The pipeline creates the following directories, in order: `01-qc/`, `02-salmon/` or `02-star/`, `03-tpm/`, `04-signatures/`, `05-tme/`, `06-LR_cal/`, and `07-TCRBCR/`.

**All-in-one TME profiling**
- `tme_profile` - A single command that inputs a TPM (genes×samples) matrix, performs signature scoring, runs six immune deconvolution methods, merges their outputs, and computes ligand–receptor scores, using the functions `calculate_sig_score`, `cibersort`, `IPS`, `estimate`, `mcpcounter`, `quantiseq`, `epic`, and `LR_cal`.

**Preprocessing**
- `fastq_qc` — Parallel FASTQ QC/trimming via **fastp**, with per-sample HTML/JSON and an optional **MultiQC** summary report under `01-qc/multiqc_report/`. Resume-friendly and prints output paths first.

**Salmon submodule (quantification, merge, and TPM)**
- `batch_salmon` — Batch **salmon quant** on paired-end FASTQs; safe R1/R2 inference; per-sample `quant.sf`; progress and preflight checks (salmon version, index meta).  
- `merge_salmon` — Recursively collect per-sample `quant.sf` and produce two matrices: **TPM** and **NumReads**.  
- `prepare_salmon` — Clean up Salmon outputs into a TPM matrix; strip version suffixes; keep `symbol`/`ENSG`/`ENST` identifiers.

**STAR submodule (alignment, counts, and TPM)**
- `batch_star_count` — Batch **STAR** alignment with `--quantMode GeneCounts`, sorted BAM + `_ReadsPerGene.out.tab`; resume-friendly summary.  
- `merge_star_count` — Merge multiple `_ReadsPerGene.out.tab` into one wide count matrix.  
- `count2tpm` — Convert counts to TPM (supports Ensembl/Entrez/Symbol/MGI; optional effective length CSV).

**Expression Annotation & Mouse to Human Mapping & log2(x+1) (Optional)**
- `anno_eset` — Harmonize/annotate an expression matrix (choose symbol/probe columns; deduplicate; aggregation method).
- `mouse2human_eset` — Convert mouse gene symbols to human gene symbols. Supports two modes: **matrix mode** (rows = genes) or **table mode** (input contains a symbol column). 
- `log2_eset` — Apply log2(x+1) to a **genes × samples** expression matrix.

**Pathway / signature scoring**
- `calculate_sig_score` — Sample‑level signature scores via `pca`, `zscore`, `ssgsea`, or `integration`. 
  Supports the following signature **groups** (space‑ or comma‑separated), or `all` to merge them:
  - `go_bp`, `go_cc`, `go_mf`
  - `signature_collection`, `signature_tme`, `signature_sc`, `signature_tumor`, `signature_metabolism`
  - `kegg`, `hallmark`, `reactome`

**Immune deconvolution and scoring**
- `cibersort` — CIBERSORT wrapper/implementation with permutations, quantile normalization, absolute mode.
- `quantiseq` — quanTIseq deconvolution with `lsei` or robust norms (`hampel`, `huber`, `bisquare`); tumor‑gene filtering; mRNA scaling.
- `epic` — EPIC cell fractions using `TRef`/`BRef` references.
- `estimate` — ESTIMATE immune/stromal/tumor purity scores.
- `mcpcounter` — MCPcounter infiltration scores.
- `IPS` — Immunophenoscore (AZ/SC/CP/EC + total).
- `bayesprism` — Bayesian deconvolution with a single-cell reference; standalone optional workflow outside the default `tme_profile` / `runall` six-method bundle.

**Clustering / decomposition**
- `tme_cluster` — k‑means with **automatic k** via KL index (Hartigan–Wong), feature selection and standardization.
- `nmf` — NMF‑based clustering (auto‑selects k) with PCA plot and top features.

**Ligand–receptor**
- `LR_cal` — Ligand–receptor interaction scoring using cancer‑type specific networks.

**HLA typing**
- `hla_typing` - Batch HLA typing from a BAM directory: extract HLA reads, run SpecHLA per sample, and merge HLA genotype results.
- `extract_hla_read` - Extract HLA-related reads from BAM/CRAM into FASTQ files for downstream typing.
- `spechla` - High-resolution HLA typing from paired HLA FASTQ reads using SpecHLA.

**TCR/BCR repertoire**
- `trust4` — TRUST4-based TCR/BCR repertoire reconstruction. In `runall`, Salmon mode uses the cleaned FASTQs from `01-qc/`, while STAR mode uses the BAM files from `02-star/`; results are written to `07-TCRBCR/`.

**Alternative splicing**
- `suppa` - Export human event PSI matrices from Salmon outputs, with optional isoform PSI when a matching GTF is supplied.

---

## Input Requirements
- **FASTQ layout**: paired-end by default. Filenames end with `*_1.fastq.gz` / `*_2.fastq.gz` (configurable via `--suffix1`).
- **Expression matrix orientation**: **genes × samples** by default.
- **Output file delimiters**: automatically inferred from the file extension; .csv and .tsv/.txt are recommended.

---

## Command‑line usage

### From FASTQ to TME - `runall`

#### How `runall` passes options
`runall` defines a small set of top-level options (e.g., `--mode/--outdir/--fastq/--threads/--batch_size`). Any unrecognized options are forwarded to the corresponding sub-steps. This keeps `runall` flexible as sub-commands evolve.

Below are **two fully wired workflows** handled by `iobrpy runall`.  

#### Salmon mode
```bash
iobrpy runall \
  --mode salmon \
  --outdir "/path/to/outdir" \
  --fastq "/path/to/fastq" \
  --threads 8 \
  --batch_size 1 \
  --index "/path/to/salmon/index" \
  --project MyProj
```
#### STAR mode
```bash
iobrpy runall \
  --mode star \
  --outdir "/path/to/outdir" \
  --fastq "/path/to/fastq" \
  --threads 8 \
  --batch_size 1 \
  --index "/path/to/star/index" \
  --project MyProj
```

---

### Option legend for the `runall` examples

#### Common options
| Flag | Purpose |
|---|---|
| `--mode {salmon / star}` | Select backend (Salmon quant vs. STAR align+count) |
| `--outdir <DIR>` | Root output directory (creates the standardized layout) |
| `--fastq <DIR>` | Raw FASTQ dir |
| `--index <DIR>` | Salmon : path to **Salmon index**; STAR : path to **STAR index** |
| `--project <STR>` | Prefix for merged outputs |
| `--threads <INT>` / `--batch_size <INT>` | Global concurrency/batching |

---

### Expected layout
```
# Salmon mode：
/path/to/outdir
|-- 01-qc
|   |-- <sample>_1.fastq.gz
|   |-- <sample>_2.fastq.gz
|   |-- <sample>_fastp.html
|   |-- <sample>_fastp.json
|   |-- <sample>.task.complete
|   `-- multiqc_report
|       `-- multiqc_fastp_report.html
|-- 02-salmon
|   |-- <sample>
|   |   `-- quant.sf
|   |-- MyProj_salmon_count.tsv.gz
|   `-- MyProj_salmon_tpm.tsv.gz
|-- 03-tpm
|   |-- prepare_salmon.csv
|   `-- tpm_matrix.csv
|-- 04-signatures
|   `-- calculate_sig_score.csv
|-- 05-tme
|   |-- cibersort_results.csv
|   |-- epic_results.csv
|   |-- quantiseq_results.csv
|   |-- IPS_results.csv
|   |-- estimate_results.csv
|   |-- mcpcounter_results.csv
|   `-- deconvo_merged.csv
|-- 06-LR_cal
|   `-- lr_cal.csv
`-- 07-TCRBCR
    |-- <sample>/
    |   |-- TRUST_<sample-prefix>_report.tsv
    |   `-- <sample>.TRUST4.done
    |-- trust4_immdata.csv
    |-- trust4_immune_indices.csv
    `-- .trust4.done

# STAR mode：
/path/to/outdir
|-- 01-qc
|   |-- <sample>_1.fastq.gz
|   |-- <sample>_2.fastq.gz
|   |-- <sample>_fastp.html
|   |-- <sample>_fastp.json
|   |-- <sample>.task.complete
|   `-- multiqc_report
|       `-- multiqc_fastp_report.html
|-- 02-star
|   |-- <sample>/
|   |-- <sample>__STARgenome/
|   |-- <sample>__STARpass1/
|   |-- <sample>_STARtmp/
|   |-- <sample>_Aligned.sortedByCoord.out.bam
|   |-- <sample>_Log.final.out
|   |-- <sample>_Log.out
|   |-- <sample>_Log.progress.out
|   |-- <sample>_ReadsPerGene.out.tab
|   |-- <sample>_SJ.out.tab
|   |-- <sample>.task.complete
|   |-- .batch_star_count.done
|   |-- .merge_star_count.done
|   `-- MyProj.STAR.count.tsv.gz
|-- 03-tpm
|   |-- count2tpm.csv
|   `-- tpm_matrix.csv
|-- 04-signatures
|   `-- calculate_sig_score.csv
|-- 05-tme
|   |-- cibersort_results.csv
|   |-- epic_results.csv
|   |-- quantiseq_results.csv
|   |-- IPS_results.csv
|   |-- estimate_results.csv
|   |-- mcpcounter_results.csv
|   `-- deconvo_merged.csv
|-- 06-LR_cal
|   `-- lr_cal.csv
`-- 07-TCRBCR
    |-- <sample>/
    |   |-- TRUST_<sample-prefix>_report.tsv
    |   `-- <sample>.TRUST4.done
    |-- trust4_immdata.csv
    |-- trust4_immune_indices.csv
    `-- .trust4.done
```

---

### Output Reference

#### Standard layout (produced by `iobrpy runall`)
- `01-qc/` — fastp outputs; a resume flag `.fastq_qc.done` is written when the step completes.
- `02-salmon/` **or** `02-star/` — quantification/alignment + merged matrices; resume flags like `.batch_salmon.done`, `.merge_salmon.done`, or `.merge_star_count.done`.
- `03-tpm/tpm_matrix.csv` — **log2(x+1)** matrix produced from the upstream TPM matrix (`prepare_salmon.csv` in Salmon mode or `count2tpm.csv` in STAR mode).
- `04-signatures/` — signature scoring results (file: `calculate_sig_score.csv`).
- `05-tme/` — deconvolution outputs from multiple methods + `deconvo_merged.csv`.
- `06-LR_cal/` — ligand–receptor results `lr_cal.csv`.
- `07-TCRBCR/` — per-sample TRUST4 repertoire outputs plus batch-level immune repertoire summaries.

#### Salmon mode (`02-salmon/`)
- Per-sample Salmon folders containing `quant.sf` (from `batch_salmon`). A `.batch_salmon.done` flag is written after completion.
- Merged matrices (from `merge_salmon`):
  - `<PROJECT>_salmon_tpm.tsv[.gz]`
  - `<PROJECT>_salmon_count.tsv[.gz]`  
  A `.merge_salmon.done` flag is written after completion.
- `03-tpm/prepare_salmon.csv` — cleaned genes × samples TPM matrix produced by `prepare_salmon` (default `--return_feature symbol` unless overridden).
- `03-tpm/tpm_matrix.csv` — **log2(x+1)** matrix produced by `log2_eset` from `prepare_salmon.csv`.

#### STAR mode (`02-star/`)
- Per-sample STAR outputs (BAM, logs, `*_ReadsPerGene.out.tab`, etc.).
- Merged counts (from `merge_star_count`):
  - `<PROJECT>.STAR.count.tsv.gz` . A `.merge_star_count.done` flag is written after completion.
- `03-tpm/count2tpm.csv` — TPM matrix produced by `count2tpm` from the merged STAR ReadPerGene/count matrix.
- `03-tpm/tpm_matrix.csv` — **log2(x+1)** matrix produced by `log2_eset` from `count2tpm.csv`.

#### Signatures (`04-signatures/`)
- `calculate_sig_score.csv` — per-sample pathway/signature scores. Columns correspond to the selected signature set and method (`integration`, `pca`, `zscore`, or `ssgsea`). 

#### Deconvolution (`05-tme/`)
Each method writes a single table named `<method>_results.csv`:

- `cibersort_results.csv` — columns suffixed with `_CIBERSORT`. Note whether `--perm` and `--QN` were used.
- `quantiseq_results.csv` — quanTIseq fractions. Document the chosen `--method {lsei|hampel|huber|bisquare}` and flags like `--arrays`, `--tumor`, `--scale_mrna`, `--signame`.
- `epic_results.csv` — EPIC fractions; record the reference profile used (`--reference {TRef|BRef|both}`).
- `estimate_results.csv` — ESTIMATE immune/stromal/purity scores; columns suffixed `_estimate`.
- `mcpcounter_results.csv` — MCPcounter scores; columns suffixed `_MCPcounter`.
- `IPS_results.csv` — IPS sub-scores and total score.

**Merged table**
- `deconvo_merged.csv` — produced by `runall` after all deconvolution methods finish; normalizes the sample index to a column named `ID` and outer-joins by sample ID across methods.

#### Ligand–receptor (`06-LR_cal/`)
- `lr_cal.csv` — ligand–receptor scoring table from `LR_cal`. Record the `--data_type {count|tpm}` and the `--id_type` you used.

#### TCR/BCR repertoire (`07-TCRBCR/`)
- Input is selected automatically: Salmon mode analyzes paired cleaned FASTQs in `01-qc/`; STAR mode analyzes BAM files in `02-star/`.
- `<sample>/TRUST_<sample-prefix>_report.tsv` — per-sample TRUST4 clonotype report.
- `<sample>/<sample>.TRUST4.done` — per-sample completion flag.
- `trust4_immdata.csv` — combined immune repertoire records generated from all discovered `*_report.tsv` files.
- `trust4_immune_indices.csv` — sample-level immune repertoire indices generated during post-processing.
- `.trust4.done` — `runall` completion flag for the entire `07-TCRBCR/` step.

---

## Developer Notes

IOBRpy is organized into three main layers so the core bioinformatics workflows can be used independently or paired with AI coding agents:

1. **Core bioinformatics package (`src/iobrpy/`)**:
   - `main.py` defines the native `iobrpy` CLI entrypoint, dispatching modular analysis scripts under `workflow/` (FASTQ QC, Salmon/STAR processing, signature scoring, TME deconvolution, ligand–receptor scoring, clustering, TRUST4, HLA typing, and SUPPA), `bayesprism/`, and `SpecHLA/`.
   - `RAG_MCP/iobrpy_required_params.json` stores the authoritative command and parameter specification used to validate CLI invocations and prevent unsupported flags.
2. **Workflow skill, agent harness, and MCP server (`agent-harness/iobrpy_cli/iobrpy/`)**:
   - Exposes `iobrpy-cli` (CLI helpers) and `iobrpy-cli-mcp` (local MCP server).
   - Organized into modular Python helpers for directory scanning and content-based file recognition (`pipeline_map*.py`), workflow recommendations (`mcp_recommendation.py`, `mcp_next_steps.py`), pre-execution guardrails and confirmation prompts (`mcp_confirmation.py`), native execution (`mcp_execution.py`), and automated client registration (`agent_install.py`). See [`agent-harness/ARCHITECTURE.md`](./agent-harness/ARCHITECTURE.md) for the full module map.
   - `agent_assets/` contains the plain-text Markdown skill (`/iobrpy`) and plugin manifests for Claude Code and Codex.
3. **Result-review skill (`agent-harness/iobrpy_result/agent_assets/`)**:
   - Packages `/iobrpy-result` as plain-text Markdown instructions (`SKILL.md`) plus domain reference guides (`references/`) covering provenance classification, study-design review, cross-method signal robustness, method-specific interpretation, and figure quality checks.

### High-Interest Components for Adapting to Other Projects

Developers wishing to adapt this agentic architecture to other bioinformatics pipelines or scientific CLIs may find the following components most reusable:

- **Declarative CLI parameter registry (`src/iobrpy/RAG_MCP/iobrpy_required_params.json`)**: A lightweight pattern for constraining an AI agent to documented commands, flags, and parameter meanings.
- **Content-based project scanner and MCP server (`agent-harness/iobrpy_cli/iobrpy/pipeline_map*.py`, `mcp_server.py`, `mcp_confirmation.py`)**: A reusable template for inspecting existing analysis directories by file schema/content (rather than filenames alone), ranking next steps, and adding pre-execution safety guardrails.
- **Multi-client skill/MCP installer (`agent-harness/iobrpy_cli/iobrpy/agent_install.py`)**: Automates installing, updating, and diagnosing (`agent status`) skills, plugins, and MCP server entries across both Claude Code and Codex CLI.
- **Paired Markdown skill templates (`agent-harness/*/agent_assets/`)**: Demonstrates how to separate workflow orchestration (`/iobrpy`) from statistical auditing, visualization, and cautious interpretation (`/iobrpy-result`) using editable plain-text Markdown files.

### Getting Started with Local Customization

```bash
git clone https://github.com/IOBR/IOBRpy.git
cd IOBRpy
pip install -e .
```

- **Editing Python workflows or MCP helpers**: Changes take effect immediately in editable mode; restart Claude Code or Codex to reload `iobrpy-cli-mcp`.
- **Editing Markdown skills or reference guides**: Update the files under `agent-harness/iobrpy_cli/iobrpy/agent_assets/` or `agent-harness/iobrpy_result/agent_assets/`, then refresh the client copies and restart your agent client:

```bash
iobrpy-cli agent install --client all --force
```

---

## Contact / Support
- Issues: https://github.com/IOBR/IOBRpy/issues
- Maintainers: [ Haonan Huang ] (email = 13432263093@163.com); [ Dongqiang Zeng ] (email = interlaken@smu.edu.cn)
