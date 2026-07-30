# Generic Seurat marker dotplot with cluster / feature-block separator lines.
#
# Dependencies: Seurat, tidyverse (dplyr, ggplot2)
#
# Usage:
#   source("generic_seurat_marker_dotplot_with_lines.R")
#   marker_dotplot_with_lines(sobj, assay = "RNA", n = 7, group_by = "celltype")

#' Select top markers per cluster from a FindAllMarkers-style data frame.
#'
#' Global dedup first (each feature assigned to its best cluster), then up to n
#' features per cluster. Tie-break: rank_col, p_val, avg_log2FC, feature name.
#'
#' @param markers Data frame with cluster, p_val, avg_log2FC, and feature column.
#' @param n Max features per cluster.
#' @param cluster_levels Factor levels for cluster column.
#' @param rank_col Column to rank by (e.g. "score" or "avg_log2FC").
#' @param feature_col Feature identifier column (default "gene").
prepare_top_markers <- function(
    markers,
    n,
    cluster_levels,
    rank_col = "score",
    feature_col = "gene"
) {
  markers$cluster <- factor(markers$cluster, levels = cluster_levels)
  markers %>%
    arrange(desc(.data[[rank_col]]), p_val, desc(avg_log2FC), .data[[feature_col]]) %>%
    distinct(!!rlang::sym(feature_col), .keep_all = TRUE) %>%
    group_by(cluster) %>%
    slice_head(n = n) %>%
    ungroup() %>%
    arrange(cluster)
}


#' Run FindAllMarkers and add default score column if missing.
run_findallmarkers_scored <- function(
    sobj,
    assay,
    group_by,
    only_pos = TRUE
) {
  Idents(sobj) <- group_by
  m <- FindAllMarkers(
    object = sobj,
    assay = assay,
    only.pos = only_pos,
    group.by = group_by
  )
  if (!"score" %in% colnames(m)) {
    m$score <- (m$pct.1 - m$pct.2) * m$avg_log2FC
  }
  m
}


#' Seurat DotPlot with dashed lines separating clusters and top-feature blocks.
#'
#' Primary arguments: \code{assay} and \code{n}. Works with any Seurat assay.
#'
#' @param sobj Seurat object.
#' @param assay Assay name for DotPlot / FindAllMarkers.
#' @param n Number of top features per cluster.
#' @param group_by Metadata column for grouping.
#' @param markers Optional precomputed marker table; if NULL, runs FindAllMarkers.
#' @param rank_col Column for ranking top features ("score" or "avg_log2FC").
#' @param feature_col Feature column name in markers table.
#' @param only_pos Passed to FindAllMarkers when markers is NULL.
#' @param title Plot title.
#' @param y_label Y-axis label after coord_flip.
#' @param out_prefix If set, save PDF and PNG to this path prefix.
#' @param width Plot width in inches.
#' @param dpi PNG resolution.
#' @param return_plot Return ggplot object (invisible if FALSE and saved).
marker_dotplot_with_lines <- function(
    sobj,
    assay,
    n = 7,
    group_by,
    markers = NULL,
    rank_col = "score",
    feature_col = "gene",
    only_pos = TRUE,
    title = NULL,
    y_label = "Feature",
    out_prefix = NULL,
    width = 10,
    dpi = 150,
    return_plot = TRUE
) {
  if (missing(assay)) stop("assay is required")
  if (missing(group_by)) stop("group_by is required")

  ct_levels <- levels(sobj[[group_by, drop = TRUE]])
  if (is.null(markers)) {
    markers <- run_findallmarkers_scored(sobj, assay = assay, group_by = group_by, only_pos = only_pos)
  }
  if (!rank_col %in% colnames(markers)) {
    stop("rank_col '", rank_col, "' not found in markers table")
  }
  if (!feature_col %in% colnames(markers)) {
    stop("feature_col '", feature_col, "' not found in markers table")
  }

  top <- prepare_top_markers(
    markers = markers,
    n = n,
    cluster_levels = ct_levels,
    rank_col = rank_col,
    feature_col = feature_col
  )

  if (nrow(top) == 0) {
    warning("No features selected for dotplot")
    return(invisible(NULL))
  }

  features_ordered <- top[[feature_col]]

  # Regulon-block separators (horizontal after coord_flip) -> geom_vline before flip
  yintlines <- cumsum(rev(table(top$cluster))) + 0.5
  yintlines <- yintlines[seq_len(length(yintlines) - 1L)]

  # Cell-type separators (vertical after coord_flip) -> geom_hline before flip
  n_clusters <- length(ct_levels)
  xintlines <- seq_len(n_clusters) + 0.5
  xintlines <- xintlines[seq_len(length(xintlines) - 1L)]

  p <- DotPlot(
    sobj,
    features = rev(features_ordered),
    group.by = group_by,
    assay = assay
  ) +
    geom_vline(
      xintercept = yintlines,
      linetype = "dotted",
      linewidth = 0.3,
      colour = "grey40"
    ) +
    geom_hline(
      yintercept = xintlines,
      linetype = "dotted",
      linewidth = 0.3,
      colour = "grey40"
    ) +
    coord_flip() +
    labs(title = title, x = group_by, y = y_label) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

  if (!is.null(out_prefix)) {
    plot_h <- max(8, nrow(top) * 0.25)
    ggsave(paste0(out_prefix, ".pdf"), p, width = width, height = plot_h)
    ggsave(paste0(out_prefix, ".png"), p, width = width, height = plot_h, dpi = dpi)
  }

  if (return_plot) invisible(p) else invisible(NULL)
}
