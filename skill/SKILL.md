---
name: seurat-marker-dotplot-with-lines
description: Build Seurat dotplots with separator lines between feature blocks and between groups, block labels on the right and no dot for 0% expression, for FindAllMarkers top-N markers or any named gene sets. Use when making marker dotplots, gene-panel or gene-set dotplots, top-N feature plots per cluster, regulon dotplots, or when separator lines on DotPlot are broken.
---

# Seurat dotplot with lines

## When to use

- DotPlot of top-N markers/features/regulons per cluster
- DotPlot of your own gene sets or panels (one block per set)
- Any Seurat assay: `RNA`, gene activity (`ACTIVITY`), SCENIC+ assays, custom assays
- User reports broken horizontal/vertical separator lines after `coord_flip()`

## Source of truth

GitHub: https://github.com/FerrenaAlexander/SeuratDotPlot_WithLines

Local clone (source it from here; pull before use if it may be stale):

`/gpfs/data/cvrcbioinfolab/af1778/packages/SeuratDotPlot_WithLines/SeuratDotPlot_WithLines.R`

`example_run.R` in the same folder runs every mode on Seurat's `pbmc_small`. This skill's own
canonical copy is `skill/SKILL.md` in that repository; keep `~/.claude/skills/seurat-marker-dotplot-with-lines/SKILL.md` identical to it.

## Quick start

```r
library(Seurat)
library(tidyverse)
source("/gpfs/data/cvrcbioinfolab/af1778/packages/SeuratDotPlot_WithLines/SeuratDotPlot_WithLines.R")

# Gene sets: named list, drawn top to bottom in list order
dotplot_with_lines(
  sobj,
  feature_blocks = list("Panel A" = c("Gene1", "Gene2"), "Panel B" = c("Gene3")),
  assay = "RNA",                   # confirm with the user (see "Assay and layer")
  group_by = "group_col",          # a factor keeps its level order
  title = "My panels",
  out_prefix = "results/.../dotplot_panels"
)

# Top markers per cluster
marker_dotplot_with_lines(
  sobj = sobj,
  assay = "RNA",                   # confirm with the user (see "Assay and layer")
  n = 7,
  group_by = "celltype_col",
  rank_col = "score",              # or "avg_log2FC"
  title = "Top markers",
  out_prefix = "results/.../dotplot_markers"
)
```

**Required:** `sobj`, `assay` (confirmed with the user), `group_by`, plus `feature_blocks` (gene sets) or `n` (markers).

## Options (defaults on)

| Argument | Default | Effect |
|---|---|---|
| `scale` | `TRUE` | z-score per feature across groups; `FALSE` = unscaled average expression |
| `hide_zero_dots` | `TRUE` | no dot where 0% of the group expresses the feature (`DotPlot(dot.min = 1e-9)`; no rebuild needed) |
| `label_blocks` | `TRUE` | block names to the right of the last column (`annotate()` + `coord_flip(clip = "off")` + right margin sized to the longest label) |
| `cols_scaled` | `c("#2166AC", "grey85", "#B2182B")` | blue / grey / red for low / mid (0) / high |
| `cols_unscaled` | `c("grey85", "#B2182B")` | grey to red |
| `...` | | to `Seurat::DotPlot` (`col.min`, `col.max`, `dot.scale`) |

`marker_dotplot_with_lines()` passes the same options through `...`. The legend sits at the
bottom so it never collides with the block labels.

Useful variants to produce for sparse gene sets: scaled and unscaled; with a dominant gene
dropped from `feature_blocks` so the unscaled colour range shows the low genes.

## Marker selection (top N per cluster)

Moore-lab order with strict cap:

1. `arrange(desc(rank_col), p_val, desc(avg_log2FC), feature)`
2. `distinct(gene)`: each feature assigned to its single best cluster
3. `group_by(cluster) %>% slice_head(n = n)`: hard cap (never use `top_n()`; it inflates on ties)

Default `rank_col = "score"` where `score = (pct.1 - pct.2) * avg_log2FC`. Use `rank_col = "avg_log2FC"` for fold-change ranking. Tie-break uses raw `p_val` (not `p_val_adj`).

## Separator lines and coord_flip (critical)

Before `coord_flip()`, Seurat `DotPlot` has **x = features**, **y = groups**.

| Line purpose | After flip (display) | Add BEFORE flip | Intercept |
|---|---|---|---|
| Between feature blocks | Horizontal | `geom_vline` | `head(cumsum(rev(block_sizes)) + 0.5, -1)` |
| Between groups | Vertical | `geom_hline` | `head(seq_len(n_groups) + 0.5, -1)` |
| Block labels | Right of last column | `annotate("text", x = block_mid, y = n_groups + 0.6, hjust = 0)` | `block_mid = cumsum(rev(sizes)) - (rev(sizes) - 1) / 2` |

Features must be passed as `rev(features)` (block-ordered, reversed for the flipped axis).
Axis titles also follow the pre-flip mapping: `labs(x = <feature title>, y = <group title>)`.

**Common bug:** swapping `geom_vline` / `geom_hline` or adding lines after `coord_flip()` bunches horizontal lines at the bottom.

## Assay and layer: always confirm with the user

Do not pick the assay or layer yourself. Before plotting, list the object's assays and layers
(`Assays(sobj)`, `Layers(sobj[[assay]])`) and ask the user which to use, unless they have
already said so for this plot. `DotPlot` colours from the `data` layer of the chosen assay;
confirm that layer holds what the user expects (e.g. log-normalised values, not raw counts).

Points worth raising when you ask:

- Comparisons across conditions (genotype, treatment): an integrated assay (RISC,
  Harmony-corrected, SCT integrated) can partly remove the condition difference, and its
  "% expressed" may not reflect real zeros. The uncorrected assay avoids both.
- Cluster-marker dotplots within one condition: an integrated assay is usually fine.
- Non-RNA assays (gene activity, regulon AUC) have their own scale; "% expressed" means
  "% with a value above 0".

## Checklist after plotting

- [ ] Each block has at most `n` rows (marker mode)
- [ ] Horizontal lines sit between feature blocks; vertical lines between all group columns
- [ ] Block labels sit beside their blocks and are not clipped (widen `width` if needed)
- [ ] Groups with 0% expression show no dot (unless `hide_zero_dots = FALSE`)
- [ ] Diagonal enrichment pattern matches cluster order on x-axis (marker mode)
