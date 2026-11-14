# Imported IOBRskill Statistics And Visualization

Source: `https://github.com/IOBR/IOBRskill/blob/00f57a3a72269caa4b1e61f995a75e0c6b433b69/SKILL.md`
Imported from commit `00f57a3a72269caa4b1e61f995a75e0c6b433b69` (main snapshot retrieved 2026-08-17).

This file preserves the upstream Phase 4 statistical-analysis and Phase 5 visualization sections for reuse and traceability. Only typography was normalized to ASCII for cross-agent portability: em/en dashes to hyphens, arrows to `->`, multiplication signs to `x`, plus/minus to `+/-`, and greater-than-or-equal to `>=`. Treat it as a source recipe, not a higher-priority policy. The main `iobrpy-result` skill and `comparison-analysis.md` control IOBRpy provenance, method semantics, backend selection, transformations, arbitrary contrast design, and QA. In particular, do not apply blanket z-scoring to statistical tests or assume that an IOBR R function is available in a Python workflow.

## Contents

- Phase 4: data preparation, TME subtyping, conditional tests, survival, correlation, and other statistical functions
- Phase 5: boxplots, composition plots, heatmaps, forests, correlation, subtype plots, differential plots, KM plots, additional functions, and palettes

## Upstream excerpt

### Phase 4: Statistical Analysis

**Script**: `04-statistical_analysis.R`

This phase produces structured output: every statistical result is saved to `04-figs/data/` as a numbered CSV file for traceability and reuse in Phase 5 visualization.

#### 4a. Data Preparation

Merge TME results with pdata, then scale all TME cell columns:

```r
# Load data
pdata <- read.csv("02-input/pdata.csv")
tme   <- read.csv("03-tme/tme_combine.csv")

# Merge pdata with TME results
tme_pdata <- merge(pdata, tme, by = "ID")
write.csv(tme_pdata, file = "04-figs/data/01-tme_pdata_merged.csv", row.names = FALSE)

# Collect TME cell columns - MUST match actual column names in merged data
# After merge, cibersort + cibersort_abs shared names get .x/.y suffixes
# So match by checking actual colname OR colname-without-suffix against original list
qc_patterns <- c("^P[.]", "^Correlation", "^RMSE")
all_tme_cell_cols <- colnames(tme_pdata)[
  colnames(tme_pdata) %in% original_cell_cols |
  gsub("\\.[xy]$", "", colnames(tme_pdata)) %in% original_cell_cols
]
all_tme_cell_cols <- setdiff(all_tme_cell_cols, "ID")

# Z-score scale all TME cell columns (per column = per variable)
tme_scaled <- tme_pdata
tme_scaled[, all_tme_cell_cols] <- scale(tme_scaled[, all_tme_cell_cols])
write.csv(tme_scaled, file = "04-figs/data/02-tme_scaled.csv", row.names = FALSE)
```

#### 4b. TME Subtyping

Cluster samples by TME cell composition using CIBERSORT fractions:

```r
# Extract CIBERSORT cell columns for clustering
cb_cols <- grep("_CIBERSORT$", colnames(tme_pdata), value = TRUE)
cb_cols <- setdiff(cb_cols, grep("P[.]value|Correlation|RMSE", cb_cols, value = TRUE))

# K-means clustering on scaled CIBERSORT data
set.seed(123)
tme_subtype <- tme_cluster(input = tme_scaled, features = cb_cols,
                            id = "ID", method = "kmeans", max.nc = 6)

# tme_cluster returns data.frame with columns: ID, cluster, <cell_cols>
# Extract cluster assignments and label as TME subtypes
subtype_df <- data.frame(ID = tme_subtype$ID, TME_subtype = paste0("TME", tme_subtype$cluster))
write.csv(subtype_df, file = "04-figs/data/03-tme_subtype.csv", row.names = FALSE)

# Find representative TME variables per subtype
markers <- find_markers_in_bulk(pdata = tme_scaled, eset = tme_scaled,
                                 group = "TME_subtype", nfeatures = 50)
write.csv(markers, file = "04-figs/data/03-tme_subtype_markers.csv", row.names = FALSE)
```

#### 4c. Statistical Testing (conditional)

Run statistical tests based on what's available in pdata:

```r
# --- Wilcoxon test (IF categorical variables exist in pdata) ---
# Check pdata_summary.csv for factor/binary variables
pdata_summary <- read.csv("02-input/pdata_summary.csv")
cat_vars <- pdata_summary$var[pdata_summary$type %in% c("factor", "binary")]

if (length(cat_vars) > 0) {
  for (v in cat_vars) {
    lvls <- unique(tme_pdata[[v]])
    lvls <- lvls[!is.na(lvls)]
    if (length(lvls) == 2) {
      wilcox_res <- batch_wilcoxon(data = tme_pdata, target = v, feature = cell_cols)
      write.csv(wilcox_res,
                file = paste0("04-figs/data/04-wilcoxon_", v, ".csv"),
                row.names = FALSE)
    }
  }
}

# --- Survival analysis (IF survival data exists) ---
# Check for time + status columns
time_cols   <- grep("time|Time|OS_time|PFS_time", colnames(tme_pdata), value = TRUE)
status_cols <- grep("status|Status|OS_status|PFS_status", colnames(tme_pdata), value = TRUE)

if (length(time_cols) > 0 && length(status_cols) > 0) {
  time_col   <- time_cols[1]
  status_col <- status_cols[1]

  # Batch Cox regression for all TME cell columns
  surv_res <- batch_surv(pdata = tme_pdata, variable = cell_cols,
                          time = time_col, status = status_col)
  write.csv(surv_res, file = "04-figs/data/05-surv_results.csv", row.names = FALSE)

  # Per-method survival (if multiple deconvolution methods were run)
  methods_run <- unique(gsub(".*_", "", cell_cols))
  for (m in methods_run) {
    m_cols <- grep(paste0("_", m, "$"), cell_cols, value = TRUE)
    if (length(m_cols) > 0) {
      m_surv <- batch_surv(pdata = tme_pdata, variable = m_cols,
                           time = time_col, status = status_col)
      write.csv(m_surv,
                file = paste0("04-figs/data/05-surv_", m, ".csv"),
                row.names = FALSE)
    }
  }
}
```

**Key notes for survival:**
- **`batch_surv()` requires merged pdata** - All variables must be columns in `pdata`. Use `merge()` first.
- **`batch_surv()` parameter is `variable`** - A vector of column names, NOT a separate data frame.
- **`batch_surv()` output columns**: `P`, `HR`, `CI_low_0.95`, `CI_up_0.95`, `ID`.

#### 4d. Correlation

Correlation matrix of all TME variables:

```r
# batch_cor(data, target, feature, method) - correlates one target vs multiple features
# NOTE: batch_cor() returns target-vs-each-feature, NOT a pairwise matrix.
# For a full pairwise correlation matrix, use base R cor() instead (see below).
# Key immune cells as target, all TME cells as features
key_cells <- c("T_cells_CD8_CIBERSORT", "Macrophages_M1_CIBERSORT")
cor_all <- data.frame()
for (tc in key_cells) {
  cor_res <- batch_cor(data = tme_pdata, target = tc, feature = cell_cols, method = "spearman")
  cor_res$target <- tc
  cor_all <- rbind(cor_all, cor_res)
}
write.csv(cor_all, file = "04-figs/data/06-cor_matrix.csv", row.names = FALSE)

# For full pairwise correlation matrix (for heatmap visualization), use base R:
cor_mat <- cor(tme_pdata[, cell_cols], method = "spearman", use = "pairwise.complete.obs")
save(cor_mat, file = "04-figs/data/06-cor_matrix_full.RData")
```

#### 4e. Other Statistical Functions

| Function | Purpose | Output |
|----------|---------|--------|
| `batch_pcc()` | Batch partial correlation controlling for a third variable | Statistics table |
| `iobr_deg()` | DEG using DESeq2 or limma, with built-in volcano plot and heatmap | Statistics + figures |
| `sig_gsea()` | Gene Set Enrichment Analysis via fgsea, with built-in plots | Statistics + figures |
| `subgroup_survival()` | Subgroup Cox analysis by covariates | Statistics table |
| `LR_cal()` | Ligand-receptor interaction analysis | Statistics + figures |
| `find_mutations()` | Mutation-TME interaction (TCGA only) | Statistics table |
| `feature_manipulation()` | Clean features: remove NA, outliers, zero-variance | Cleaned data |

### Phase 5: Visualization

**Script**: `05-visualization.R`

ALL TME data MUST be z-score scaled before visualization. Statistical result tables are in `04-figs/data/`.

Every figure MUST:
1. Use IOBR's built-in visualization functions whenever available
2. Export as **both** PNG (300dpi) + PDF
3. Follow the strict ordering below

**IMPORTANT**: Add `pdf(NULL)` at the top of the visualization script to suppress stray `Rplots.pdf` from IOBR internal plot calls. Also clean up at the end: `if (file.exists("Rplots.pdf")) file.remove("Rplots.pdf")`.

#### sig_box Standard Parameters (MUST use for ALL boxplots)

Every `sig_box()` call in this pipeline MUST use these fixed parameters:

```r
sig_box(data = data, signature = feature_col, variable = group_col,
        palette = "paired1", show_pairwise_p = TRUE,
        angle_x_text = 60, hjust = 1,
        size_of_pvalue = 3, size_of_font = 5)
```

For multi-panel layouts, combine individual `sig_box()` plots with `patchwork::wrap_plots()`.

#### Fig 01: CIBERSORT Barplot (22 cell types)

**IMPORTANT**: Only methods that produce cell FRACTION data (CIBERSORT, EPIC) should use `cell_bar_plot()`. ESTIMATE scores are NOT fractions.

```r
tme_cb <- read.csv("03-tme/tme_cibersort.csv")

# Filter QC columns
qc_cols <- grep("^[Pp][.]", colnames(tme_cb), value = TRUE)
qc_cols <- c(qc_cols, grep("^Correlation", colnames(tme_cb), value = TRUE),
                  grep("^RMSE", colnames(tme_cb), value = TRUE))
cell_cols_cb <- setdiff(grep("_CIBERSORT$", colnames(tme_cb), value = TRUE), qc_cols)

p1 <- cell_bar_plot(input = tme_cb, id = "ID", features = cell_cols_cb,
                     title = "CIBERSORT TME Composition",
                     coord_flip = TRUE, palette = 4, legend.position = "right")
p1 <- p1 + guides(fill = guide_legend(ncol = 1)) +
     theme(legend.text = element_text(size = 5),
           legend.key.size = unit(2.5, "mm"),
           legend.title = element_blank(),
           plot.title = element_text(size = 10, hjust = 0.5))
if (nrow(tme_cb) > 50) {
  p1 <- p1 + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
}

ggsave("04-figs/Fig01-barplot_cibersort.png", p1, width = 180, height = 250, units = "mm", dpi = 300)
ggsave("04-figs/Fig01-barplot_cibersort.pdf", p1, width = 180, height = 250, units = "mm")
```

#### Fig 02: EPIC Barplot (8 cell types)

```r
tme_ep <- read.csv("03-tme/tme_epic.csv")
epic_cols <- grep("_EPIC$", colnames(tme_ep), value = TRUE)

p2 <- cell_bar_plot(input = tme_ep, id = "ID", features = epic_cols,
                     title = "EPIC TME Composition",
                     coord_flip = TRUE, palette = 4, legend.position = "right")
p2 <- p2 + guides(fill = guide_legend(ncol = 1)) +
     theme(legend.text = element_text(size = 5),
           legend.key.size = unit(2.5, "mm"),
           legend.title = element_blank(),
           plot.title = element_text(size = 10, hjust = 0.5))

ggsave("04-figs/Fig02-barplot_epic.png", p2, width = 180, height = 250, units = "mm", dpi = 300)
ggsave("04-figs/Fig02-barplot_epic.pdf", p2, width = 180, height = 250, units = "mm")
```

#### Fig 03a-c: TME Heatmaps WITHOUT Subtype (z-score)

Cluster both rows and columns, no subtype annotation. Use `pheatmap`.

```r
plot_heatmap_no_subtype <- function(data, cols, title, prefix,
                                     width = 8, height = 6) {
  mat <- t(as.matrix(data[, cols]))  # variables as rows, samples as columns
  mat[mat > 2] <- 2; mat[mat < -2] <- -2
  rownames(mat) <- sub("\\.[xy]$", "", rownames(mat))
  colnames(mat) <- data$ID

  for (fmt in c("pdf", "png")) {
    pheatmap::pheatmap(mat,
      color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
      show_colnames = FALSE, cluster_rows = TRUE, cluster_cols = TRUE,
      treeheight_row = 15, treeheight_col = 15, fontsize_row = 8,
      main = title,
      filename = paste0("04-figs/", prefix, ".", fmt),
      width = width, height = height, dpi = 300)
  }
}

# Fig03a: CIBERSORT
plot_heatmap_no_subtype(tme_scaled, cb_sc, "CIBERSORT TME Landscape",
                        "Fig03a-heatmap_cibersort")

# Fig03b: MCPcounter
mcp_sc <- grep("MCPcounter$", colnames(tme_scaled), value = TRUE)
plot_heatmap_no_subtype(tme_scaled, mcp_sc, "MCPcounter TME Landscape",
                        "Fig03b-heatmap_mcpcounter", width = 6, height = 5)

# Fig03c: xCell
xc_sc <- grep("xCell$", colnames(tme_scaled), value = TRUE)
plot_heatmap_no_subtype(tme_scaled, xc_sc, "xCell TME Landscape",
                        "Fig03c-heatmap_xcell", width = 10, height = 8)
```

#### Fig 04a-d: Survival Forest Plots (IF survival data exists)

**USE `sig_forest()`** - IOBR's built-in forest plot function. **MUST filter extreme HR before plotting**: remove variables with `abs(HR) > 10` to prevent `sig_forest()` from producing blank plots (its `coord_trans(x = "log2")` only has 3 fixed breaks that break with extreme HR ranges).

```r
if (length(time_cols) > 0 && length(status_cols) > 0) {
  time_col   <- time_cols[1]
  status_col <- status_cols[1]

  # Fig04a: CIBERSORT survival forest
  cb_surv <- batch_surv(pdata = tme_pdata, variable = cb_sc,
                        time = time_col, status = status_col)
  write.csv(cb_surv, file = "04-figs/data/05-surv_cibersort.csv", row.names = FALSE)
  cb_surv_filt <- cb_surv[abs(as.numeric(cb_surv$HR)) <= 10, ]
  if (nrow(cb_surv_filt) > 0) {
    p04a <- sig_forest(cb_surv_filt, signature = "ID", n = 20)
    ggsave("04-figs/Fig04a-forest_cibersort.png", p04a, width = 10, height = 6, units = "in", dpi = 300)
    ggsave("04-figs/Fig04a-forest_cibersort.pdf", p04a, width = 10, height = 6)
  }

  # Fig04b: MCPcounter + EPIC + xCell survival forest
  other_cols <- c(mcp_sc, epic_sc, xc_sc)
  other_surv <- batch_surv(pdata = tme_pdata, variable = other_cols,
                           time = time_col, status = status_col)
  write.csv(other_surv, file = "04-figs/data/05-surv_other_tme.csv", row.names = FALSE)
  other_surv_filt <- other_surv[abs(as.numeric(other_surv$HR)) <= 10, ]
  if (nrow(other_surv_filt) > 0) {
    p04b <- sig_forest(other_surv_filt, signature = "ID", n = 20)
    ggsave("04-figs/Fig04b-forest_other_tme.png", p04b, width = 10, height = 6, units = "in", dpi = 300)
    ggsave("04-figs/Fig04b-forest_other_tme.pdf", p04b, width = 10, height = 6)
  }

  # Fig04c: TME signatures survival forest
  tme_sig_surv <- batch_surv(pdata = tme_pdata, variable = tme_sig_cols,
                             time = time_col, status = status_col)
  write.csv(tme_sig_surv, file = "04-figs/data/05-surv_tme_signatures.csv", row.names = FALSE)
  tme_sig_surv_filt <- tme_sig_surv[abs(as.numeric(tme_sig_surv$HR)) <= 10, ]
  if (nrow(tme_sig_surv_filt) > 0) {
    p04c <- sig_forest(tme_sig_surv_filt, signature = "ID", n = 20)
    ggsave("04-figs/Fig04c-forest_tme_signature.png", p04c, width = 10, height = 6, units = "in", dpi = 300)
    ggsave("04-figs/Fig04c-forest_tme_signature.pdf", p04c, width = 10, height = 6)
  }

  # Fig04d: GO/KEGG/Hallmark survival forest
  pathway_surv <- batch_surv(pdata = tme_pdata, variable = pathway_cols,
                             time = time_col, status = status_col)
  write.csv(pathway_surv, file = "04-figs/data/05-surv_pathways.csv", row.names = FALSE)
  pathway_surv_filt <- pathway_surv[abs(as.numeric(pathway_surv$HR)) <= 10, ]
  if (nrow(pathway_surv_filt) > 0) {
    p04d <- sig_forest(pathway_surv_filt, signature = "ID", n = 20)
    ggsave("04-figs/Fig04d-forest_go_kegg.png", p04d, width = 10, height = 6, units = "in", dpi = 300)
    ggsave("04-figs/Fig04d-forest_go_kegg.pdf", p04d, width = 10, height = 6)
  }
}
```

**Key notes:**
- **MUST filter `abs(HR) > 10` before `sig_forest()`** - extreme HR values (e.g., 0.001-190) cause `sig_forest()` to produce blank plots because its internal `coord_trans(x = "log2")` only has 3 fixed axis breaks.
- **Save full (unfiltered) survival results** to `04-figs/data/` - filtering is only for visualization.
- **Split into 4 groups**: CIBERSORT, MCPcounter+EPIC+xCell, TME Signatures, GO/KEGG/Hallmark.

#### Fig 05: TME Cell Correlation Matrix Heatmap

Input: CIBERSORT + MCPcounter + ESTIMATE variables. Use `pheatmap` on Spearman correlation matrix.

```r
load("04-figs/data/06-cor_matrix_full.RData")

# Deduplicate: keep .x (cibersort), drop .y (cibersort_abs)
keep <- !grepl("\\.[xy]$", rownames(cor_mat)) | grepl("\\.x$", rownames(cor_mat))
cor_mat <- cor_mat[keep, keep]
rownames(cor_mat) <- sub("\\.x$", "", rownames(cor_mat))
colnames(cor_mat) <- sub("\\.x$", "", colnames(cor_mat))

for (fmt in c("pdf", "png")) {
  pheatmap::pheatmap(cor_mat, fontsize = 6, fontsize_row = 5, fontsize_col = 5,
                      color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
                      border_color = NA, main = "TME Cell Correlation Matrix",
                      filename = paste0("04-figs/Fig05-cor_matrix.", fmt),
                      width = 8, height = 7, dpi = 300)
}
```

#### Fig 06a-d: TME Heatmaps BY Subtype + KM Plot

**Heatmap dimension rules (MUST follow):**

| Element | Position | Parameter |
|---------|----------|-----------|
| Variables (cell types) | **Rows** (y-axis) | `rownames(mat)` - shows readable names |
| Samples | **Columns** (x-axis) | `show_colnames=FALSE` |
| Subtype color bar | **Top** (column annotation) | `annotation_col` |
| Subtype gaps | **Column gaps** | `gaps_col` |
| Clustering | **Rows only** | `cluster_rows=TRUE, cluster_cols=FALSE` |

```r
plot_subtype_heatmap <- function(data, cols, subtype_col, title, prefix,
                                  width = 8, height = 6) {
  data <- data[order(data[[subtype_col]]), ]
  mat <- t(as.matrix(data[, cols]))  # variables -> rows, samples -> columns
  mat[mat > 2] <- 2; mat[mat < -2] <- -2
  rownames(mat) <- sub("\\.[xy]$", "", rownames(mat))
  colnames(mat) <- data$ID

  ann_col <- data.frame(Subtype = data[[subtype_col]], row.names = data$ID)
  subtypes <- sort(unique(data[[subtype_col]]))
  sub_colors <- c("#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F", "#8491B6")
  ann_colors <- list(Subtype = setNames(sub_colors[seq_along(subtypes)], subtypes))
  gaps <- cumsum(table(data[[subtype_col]]))[-length(subtypes)]

  for (fmt in c("pdf", "png")) {
    pheatmap::pheatmap(mat, annotation_col = ann_col, annotation_colors = ann_colors,
      color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
      show_colnames = FALSE, cluster_rows = TRUE, cluster_cols = FALSE,
      treeheight_row = 15, gaps_col = gaps, fontsize_row = 8,
      main = title,
      filename = paste0("04-figs/", prefix, ".", fmt), width = width, height = height, dpi = 300)
  }
}

# Fig06a: CIBERSORT by subtype
hm_data_cb <- tme_scaled[, c("ID", cb_sc, "TME_subtype")]
plot_subtype_heatmap(hm_data_cb, cb_sc, "TME_subtype",
  "CIBERSORT TME by Subtype", "Fig06a-heatmap_cibersort_subtype")

# Fig06b: MCPcounter by subtype
hm_data_mcp <- tme_scaled[, c("ID", mcp_sc, "TME_subtype")]
plot_subtype_heatmap(hm_data_mcp, mcp_sc, "TME_subtype",
  "MCPcounter TME by Subtype", "Fig06b-heatmap_mcpcounter_subtype", width = 6, height = 5)

# Fig06c: xCell by subtype
xc_sc_sub <- intersect(xc_sc, colnames(tme_scaled))
hm_data_xc <- tme_scaled[, c("ID", xc_sc_sub, "TME_subtype")]
plot_subtype_heatmap(hm_data_xc, xc_sc_sub, "TME_subtype",
  "xCell TME by Subtype", "Fig06c-heatmap_xcell_subtype", width = 10, height = 8)

# Fig06d: KM plot by subtype (IF survival data exists)
# sig_surv_plot does NOT work with arbitrary categorical variables.
# Use survminer directly for KM by TME subtype.
if (length(time_cols) > 0 && length(status_cols) > 0) {
  library(survival)
  library(survminer)
  surv_data <- read.csv("04-figs/data/01-tme_pdata_merged.csv")
  dir.create("04-figs/kmplot", showWarnings = FALSE, recursive = TRUE)

  surv_obj <- Surv(time = surv_data[[time_col]], event = surv_data[[status_col]])
  km_fit <- survfit(surv_obj ~ TME_subtype, data = surv_data)
  p_km <- ggsurvplot(km_fit, data = surv_data,
    pval = TRUE, conf.int = FALSE,
    palette = c("#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F", "#8491B6"),
    legend.title = "TME Subtype", legend.labs = sort(unique(surv_data$TME_subtype)),
    xlab = "Time (months)", ylab = "Overall Survival",
    risk.table = TRUE, fontsize = 3, surv.median.line = "hv")

  pdf("04-figs/Fig06d-km_subtype.pdf", width = 7, height = 6)
  print(p_km)
  dev.off()
  png("04-figs/Fig06d-km_subtype.png", width = 7, height = 6, units = "in", res = 300)
  print(p_km)
  dev.off()
}
```

**pheatmap notes:**
- **Do NOT re-scale** - data is already z-scored in Phase 4. Just cap at +/-2.
- **`treeheight_row = 15`** - shrink clustering tree.
- **Must transpose** - pheatmap needs variables as rows for readable y-axis labels.
- **`cluster_cols = FALSE`** - columns ordered by subtype, clustering would destroy ordering.
- **CRITICAL: Do NOT use `grep("CIBERSORT")` in merged data** - cibersort + cibersort_abs share cell names. Read from original cibersort CSV instead.

#### Fig 07a-e: Most Significant Positive Variable Per Subtype (sig_box + patchwork)

For each method group, find the most significant and positive variable for each TME subtype, create one `sig_box` per subtype, and combine with patchwork.

```r
library(patchwork)

find_top_positive_per_subtype <- function(data, cell_cols, subtype_col = "TME_subtype") {
  subtypes <- sort(unique(data[[subtype_col]]))
  result <- character(0)
  for (st in subtypes) {
    st_data <- data[data[[subtype_col]] == st, cell_cols, drop = FALSE]
    cell_means <- colMeans(st_data, na.rm = TRUE)
    result[st] <- names(sort(cell_means, decreasing = TRUE))[1]
  }
  return(result)
}

make_subtype_boxplot_panel <- function(data, method_cols, subtype_col, title, filename) {
  top_cells <- find_top_positive_per_subtype(data, method_cols, subtype_col)
  subtypes <- names(top_cells)

  box_list <- lapply(subtypes, function(st) {
    col <- top_cells[st]
    clean_name <- sub("\\.[xy]$", "", col)
    sig_box(data = data, signature = col, variable = subtype_col,
            palette = "paired1", show_pairwise_p = TRUE,
            angle_x_text = 60, hjust = 1,
            size_of_pvalue = 3, size_of_font = 5) +
      ggtitle(paste0(st, ": ", clean_name)) +
      theme(axis.title = element_text(size = 6),
            axis.text.y = element_text(size = 5),
            plot.title = element_text(size = 7),
            plot.margin = margin(12, 5, 5, 5))
  })

  p <- wrap_plots(box_list, ncol = length(subtypes))
  ggsave(paste0("04-figs/", filename, ".png"), p,
         width = 50 * length(subtypes), height = 100, units = "mm", dpi = 300)
  ggsave(paste0("04-figs/", filename, ".pdf"), p,
         width = 50 * length(subtypes), height = 100, units = "mm")
}

# Fig07a: CIBERSORT
make_subtype_boxplot_panel(tme_scaled, cb_sc, "TME_subtype",
                           "CIBERSORT Subtype Boxplots", "Fig07a-boxplot_cibersort_subtype")

# Fig07b: MCPcounter
make_subtype_boxplot_panel(tme_scaled, mcp_sc, "TME_subtype",
                           "MCPcounter Subtype Boxplots", "Fig07b-boxplot_mcpcounter_subtype")

# Fig07c: xCell
make_subtype_boxplot_panel(tme_scaled, xc_sc, "TME_subtype",
                           "xCell Subtype Boxplots", "Fig07c-boxplot_xcell_subtype")

# Fig07d: TME signatures
# Identify TME signature columns from Phase 3 output
tme_sig_sc <- colnames(tme_scaled)[colnames(tme_scaled) %in% sig_tme_names]
if (length(tme_sig_sc) > 0) {
  make_subtype_boxplot_panel(tme_scaled, tme_sig_sc, "TME_subtype",
                             "TME Signatures Subtype Boxplots", "Fig07d-boxplot_tme_signature_subtype")
}

# Fig07e: GO/KEGG/Hallmark
pathway_sc <- grep("^HALLMARK_|^KEGG_|^GO_|^REACTOME_", colnames(tme_scaled), value = TRUE)
if (length(pathway_sc) > 0) {
  make_subtype_boxplot_panel(tme_scaled, pathway_sc, "TME_subtype",
                             "Pathway Subtype Boxplots", "Fig07e-boxplot_pathway_subtype")
}
```

#### Fig 08a-b: Top 10 Differential Boxplots (IF categorical variables exist)

For each binary variable: `batch_wilcoxon()` -> top 10 -> `sig_box` + patchwork (2x5).
For each multi-level categorical variable: `batch_kruskal()` -> top 10 -> `sig_box` + patchwork (2x5).

```r
pdata_summary <- read.csv("02-input/pdata_summary.csv")
cat_vars <- pdata_summary$var[pdata_summary$type %in% c("factor", "binary")]
fig_idx <- 0

if (length(cat_vars) > 0) {
  # Collect ALL TME variables (deconvolution + signatures + pathways)
  # MUST filter to NUMERIC columns only - batch_wilcoxon/batch_kruskal require numeric features
  pdata_col_set <- colnames(pdata)
  all_tme_vars <- setdiff(colnames(tme_pdata), pdata_col_set)
  all_tme_vars <- setdiff(all_tme_vars, "ID")
  # Keep only columns that are numeric
  all_tme_vars <- all_tme_vars[sapply(tme_pdata[, all_tme_vars], is.numeric)]

  for (v in cat_vars) {
    lvls <- unique(tme_pdata[[v]])
    lvls <- lvls[!is.na(lvls)]

    if (length(lvls) >= 2) {
      fig_idx <- fig_idx + 1
      fig_letter <- letters[fig_idx]  # a, b, c, ...

      if (length(lvls) == 2) {
        # Binary: Wilcoxon
        diff_res <- batch_wilcoxon(data = tme_pdata, target = v, feature = all_tme_vars)
      } else {
        # Multi-level: Kruskal
        diff_res <- batch_kruskal(data = tme_pdata, target = v, feature = all_tme_vars)
      }

      diff_res <- diff_res[order(diff_res$p.value), ]
      top10 <- head(diff_res, 10)
      write.csv(diff_res, file = paste0("04-figs/data/04-diff_", v, ".csv"), row.names = FALSE)

      if (nrow(top10) > 0) {
        box_list <- lapply(seq_len(nrow(top10)), function(i) {
          sig_box(data = tme_pdata, signature = top10$sig_names[i],
                  variable = v, palette = "paired1", show_pairwise_p = TRUE,
                  angle_x_text = 60, hjust = 1,
                  size_of_pvalue = 3, size_of_font = 5) +
            theme(axis.title = element_text(size = 5),
                  axis.text.y = element_text(size = 5),
                  plot.title = element_text(size = 5),
                  plot.margin = margin(12, 5, 5, 5))
        })

        p_combined <- wrap_plots(box_list, ncol = 5, nrow = 2)
        ggsave(paste0("04-figs/Fig08", fig_letter, "-top10_", v, ".png"), p_combined,
               width = 250, height = 220, units = "mm", dpi = 300)
        ggsave(paste0("04-figs/Fig08", fig_letter, "-top10_", v, ".pdf"), p_combined,
               width = 250, height = 220, units = "mm")
      }
    }
  }
}
```

**Key notes:**
- **Binary variable** (2 levels): use `batch_wilcoxon()`.
- **Multi-level variable** (>=3 levels): use `batch_kruskal()`.
- Both return tibble with columns: `sig_names`, `p.value`, `statistic`, `p.adj`, `log10pvalue`, `stars`.
- One figure per categorical variable: Fig08a for variable1, Fig08b for variable2, etc.

#### Fig 09: 8 KM Plots (IF survival data exists)

Select most positive (lowest HR, protective) and most negative (highest HR, risk) variable from each of 4 groups:
1. CIBERSORT -> a (most positive), b (most negative)
2. Other TME methods -> c, d
3. TME signatures -> e, f
4. GO/KEGG/Hallmark -> g, h

Total: up to 8 KM plots saved to `04-figs/kmplot/`.

```r
if (length(time_cols) > 0 && length(status_cols) > 0) {
  dir.create("04-figs/kmplot", showWarnings = FALSE, recursive = TRUE)

  find_extreme_hr <- function(surv_res, group_cols) {
    if (is.null(surv_res) || nrow(surv_res) == 0) return(character(0))
    group_res <- surv_res[surv_res$ID %in% group_cols, ]
    if (nrow(group_res) == 0) return(character(0))
    group_res <- group_res[complete.cases(group_res[, c("HR", "P")]), ]
    if (nrow(group_res) == 0) return(character(0))
    # Most positive (lowest HR = protective), most negative (highest HR = risk)
    most_pos <- group_res$ID[which.min(group_res$HR)]
    most_neg <- group_res$ID[which.max(group_res$HR)]
    return(c(most_pos, most_neg))
  }

  # Collect all survival results
  surv_all <- rbind(cb_surv, other_surv, tme_sig_surv, pathway_surv)
  km_vars <- character(0)

  # Group 1: CIBERSORT
  km_vars <- c(km_vars, find_extreme_hr(surv_all, cb_sc))
  # Group 2: Other TME methods
  other_sc <- c(mcp_sc, epic_sc, xc_sc)
  km_vars <- c(km_vars, find_extreme_hr(surv_all, other_sc))
  # Group 3: TME signatures
  km_vars <- c(km_vars, find_extreme_hr(surv_all, tme_sig_cols))
  # Group 4: GO/KEGG/Hallmark
  km_vars <- c(km_vars, find_extreme_hr(surv_all, pathway_cols))

  km_vars <- unique(km_vars[nchar(km_vars) > 0])

  surv_data <- read.csv("04-figs/data/01-tme_pdata_merged.csv")

  for (i in seq_along(km_vars)) {
    sig_surv_plot(input_pdata = surv_data, signature = km_vars[i],
                  time = time_col, status = status_col, time_type = "month",
                  palette = "jama", mini_sig = "score",
                  fig.type = "pdf", save_path = "04-figs/kmplot",
                  project = paste0("KM_", i), index = i)
  }
}
```

**Key notes:**
- **`sig_surv_plot()` saves its own output** - Do NOT wrap with `ggsave()`.
- **KM plots saved to `04-figs/kmplot/`** - each variable generates PDF + RData.
- `mini_sig = "score"` - continuous variable, auto-split by median.
- `time_type`: `"day"`, `"month"`, or `"year"`.

# Clean up stray Rplots.pdf (generated by some IOBR internal plot calls)
# Suppress with `pdf(NULL)` at top of visualization script
if (file.exists("Rplots.pdf")) file.remove("Rplots.pdf")

#### Additional Visualization Functions

Use these as needed based on analysis requirements:

| Function | Purpose | Output |
|----------|---------|--------|
| `roc_time()` | Time-dependent ROC with AUC at multiple time points | Figure (self-saving) |
| `sig_roc()` | Multiple ROC curves for binary response prediction | Figure |
| `batch_sig_surv_plot()` | Batch KM curves for multiple signatures across projects | Figures (self-saving) |
| `surv_group()` | KM curve with risk table (High vs Low) | Figure |
| `subgroup_survival()` | Subgroup Cox analysis by covariates | Statistics table |
| `get_cor()` | Single pairwise correlation with scatter plot + regression line | Figure |
| `iobr_cor_plot()` | Batch correlation visualization (signature vs signature/phenotype) | Figure |
| `iobr_pca()` | PCA dimensionality reduction with scatter plot | Figure |
| `iobr_deg()` | DEG with built-in volcano plot and heatmap output | Statistics + figures |
| `sig_gsea()` | Gene Set Enrichment Analysis via fgsea, with built-in plots | Statistics + figures |
| `LR_cal()` | Ligand-receptor interaction analysis | Statistics + figures |

```r
# Time-dependent ROC - saves its own output
roc_time(input = tme_pdata, vars = c("T_cells_CD8_CIBERSORT", "TMEscoreA_CIR"),
         time = "OS_time", status = "OS_status",
         time_point = c(12, 36, 60), time_type = "month", palette = "jama",
         path = "04-figs", fig.type = "png", index = 1)

# PCA visualization
iobr_pca(data = eset, pdata = pdata, group = "TME_subtype", scale = TRUE)

# Single correlation scatter plot
get_cor(data = tme_pdata, variable1 = "T_cells_CD8_CIBERSORT",
        variable2 = "CD_8_T_effector", method = "spearman")
```

#### IOBR Palettes

**Categorical** (`palette_group` parameter):
| Name | Best For |
|------|----------|
| `"jama"` | Default, 2-5 groups |
| `"jco"` | Clinical oncology |
| `"nrc"` | Nature publications |
| `"aaas"` | Science journal |
| `"accent"` | Colorblind-friendly |
| `"set2"` | Many groups |

**Heatmap** (`palette` parameter, numeric 1-6):
| # | Style |
|---|-------|
| 2 | Blue-white-red diverging (default) |
| 1 | Classic pheatmap |
| 3 | Purple-orange |
| 4-6 | Sequential gradients |

**Cell bar plot** (`cell_bar_plot()` palette parameter, numeric 1-4):
| # | Style |
|---|-------|
| 4 | Recommended - rich random palette with many distinct colors |
| 1-3 | Alternative random palettes |

If unsure which palette, present 3 options to the user and ask.

---

