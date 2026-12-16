# Example: SeuratDotPlot_WithLines on Seurat's built-in pbmc_small dataset.
# Writes the images in examples/. Run from the repository folder:
#   Rscript example_run.R

suppressPackageStartupMessages({
  library(Seurat)
  library(tidyverse)
})
source("SeuratDotPlot_WithLines.R")

sobj <- SeuratObject::pbmc_small
sobj <- UpdateSeuratObject(sobj)
sobj$cluster <- factor(paste0("C", sobj$RNA_snn_res.1), levels = paste0("C", 0:2))
dir.create("examples", showWarnings = FALSE)

# 1. Top markers per cluster (FindAllMarkers), defaults: scaled, no zero dots, block labels.
marker_dotplot_with_lines(
  sobj, assay = "RNA", n = 5, group_by = "cluster",
  title = "Top 5 markers per cluster (score)",
  out_prefix = "examples/markers_scaled"
)

# 2. Your own gene sets, unscaled (grey -> red).
blocks <- list(
  "T cells" = c("CD3E", "CD3D", "LDHB", "IL7R"),
  "B cells" = c("MS4A1", "CD79A", "CD79B", "HLA-DQA1"),
  "Myeloid" = c("LYZ", "S100A9", "FCGR3A", "CST3"),
  "NK" = c("GNLY", "NKG7", "GZMB")
)
dotplot_with_lines(
  sobj, feature_blocks = blocks, assay = "RNA", group_by = "cluster", scale = FALSE,
  title = "Gene sets, unscaled", out_prefix = "examples/genesets_unscaled"
)

# 3. Same gene sets, scaled (blue - grey - red).
dotplot_with_lines(
  sobj, feature_blocks = blocks, assay = "RNA", group_by = "cluster",
  title = "Gene sets, scaled", out_prefix = "examples/genesets_scaled"
)

# 4. Seurat's old look: zero dots drawn, no block labels.
dotplot_with_lines(
  sobj, feature_blocks = blocks, assay = "RNA", group_by = "cluster",
  hide_zero_dots = FALSE, label_blocks = FALSE,
  title = "Zero dots shown, no block labels", out_prefix = "examples/genesets_classic"
)
