# SeuratDotPlot_WithLines

A Seurat-style dotplot with dotted lines between feature blocks and between groups, block
labels on the right, and no dot where a group has 0% expressing cells.

![gene sets, unscaled](examples/genesets_unscaled.png)

## Use

```r
library(Seurat)
library(tidyverse)
source("SeuratDotPlot_WithLines.R")

# Your own gene sets: a named list, drawn top to bottom in list order
dotplot_with_lines(
  sobj,
  feature_blocks = list("T cells" = c("CD3E", "CD3D"), "B cells" = c("MS4A1", "CD79A")),
  assay = "RNA",
  group_by = "celltype",
  out_prefix = "results/dotplot_genesets"   # writes .pdf and .png
)

# Top-n markers per cluster from FindAllMarkers (or pass markers = your table)
marker_dotplot_with_lines(sobj, assay = "RNA", n = 7, group_by = "celltype",
                          out_prefix = "results/dotplot_markers")
```

`example_run.R` reproduces the images in `examples/` from Seurat's built-in `pbmc_small`.

## Options

| Argument | Default | Effect |
|---|---|---|
| `scale` | `TRUE` | `TRUE`: colour is each feature's z-score across groups. `FALSE`: unscaled average expression |
| `hide_zero_dots` | `TRUE` | No dot where 0% of the group expresses the feature (`DotPlot(dot.min)` set just above 0). `FALSE` draws Seurat's minimal dot |
| `label_blocks` | `TRUE` | Block names to the right of the last column; the right margin grows to fit them |
| `cols_scaled` | blue, grey, red | Low / mid (0) / high for the scaled scale |
| `cols_unscaled` | grey, red | Low / high for the unscaled scale |
| `colour_title`, `title`, `feature_label`, `group_label` | | Text |
| `label_size` | `3` | Block-label text size |
| `out_prefix`, `width`, `height`, `dpi` | | Saving; width and height default to a size from the number of groups and features |
| `...` | | Passed to `Seurat::DotPlot` (e.g. `col.min`, `col.max`, `dot.scale`) |

`marker_dotplot_with_lines()` takes the marker-selection arguments (`n`, `markers`, `rank_col`,
`feature_col`, `only_pos`) and passes the options above through `...`.

A feature listed in more than one block is drawn once, in its first block; the later block's
label says so. Features not in the assay are dropped with a message.

## Marker selection

`prepare_top_markers()` ranks by `rank_col` (default `score = (pct.1 - pct.2) * avg_log2FC`), then
raw `p_val`, `avg_log2FC` and feature name; assigns each feature to its best cluster only; then
keeps up to `n` per cluster with `slice_head()` (not `top_n()`, which inflates on ties).

## Separator lines and coord_flip

`DotPlot` draws features on x and groups on y, and the plot is then flipped. The lines are added
before `coord_flip()`: `geom_vline` between feature blocks (horizontal on screen) and
`geom_hline` between groups (vertical on screen). Adding them after the flip, or swapping the
two, bunches the lines at the bottom.

## Claude Code skill

`skill/SKILL.md` is the Claude Code skill for this function. Copy or symlink the `skill` folder
to `~/.claude/skills/seurat-marker-dotplot-with-lines/` to use it.
