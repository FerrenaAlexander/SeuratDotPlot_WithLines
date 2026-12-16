# Seurat DotPlot with separator lines between feature blocks and between groups,
# optional block labels on the right, and no dot where 0% of a group expresses a feature.
#
# Dependencies: Seurat, tidyverse (dplyr, ggplot2)
#
# Two entry points:
#   dotplot_with_lines(sobj, feature_blocks = list(A = c(...), B = c(...)), assay = "RNA", group_by = "celltype")
#       Any named list of feature sets (gene panels, marker lists, pathways).
#   marker_dotplot_with_lines(sobj, assay = "RNA", n = 7, group_by = "celltype")
#       Top-n FindAllMarkers features per cluster, one block per cluster.
#
# Separator lines and coord_flip: DotPlot draws features on x and groups on y, and the plot is
# then flipped. Lines therefore go in BEFORE coord_flip: geom_vline between feature blocks
# (horizontal on screen) and geom_hline between groups (vertical on screen).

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


#' DotPlot of named feature blocks with separator lines.
#'
#' @param sobj Seurat object.
#' @param feature_blocks Named list of character vectors, drawn top to bottom in list order.
#'   A feature listed in more than one block is drawn once, in its first block, and the later
#'   block's label notes it. Features absent from the assay are dropped with a message.
#' @param assay Assay to plot.
#' @param group_by Metadata column for the groups (columns). A factor keeps its level order.
#' @param scale TRUE: colour is the per-feature z-score across groups (Seurat default).
#'   FALSE: colour is the unscaled average expression.
#' @param hide_zero_dots TRUE: no dot where 0% of the group expresses the feature
#'   (DotPlot dot.min set just above 0). FALSE: Seurat default, a minimal dot is drawn.
#' @param label_blocks TRUE: block names written to the right of the last column.
#' @param cols_scaled Low, mid and high colours for the scaled (z-score) scale; mid is at 0.
#' @param cols_unscaled Low and high colours for the unscaled scale.
#' @param colour_title Colour legend title; NULL picks one from \code{scale}.
#' @param title Plot title.
#' @param feature_label,group_label Axis titles (features run vertically, groups horizontally).
#' @param label_size Text size of the block labels (ggplot mm units).
#' @param out_prefix If set, save PDF and PNG to this path prefix.
#' @param width,height Inches; NULL sizes from the number of groups / features.
#' @param dpi PNG resolution.
#' @param ... Passed to Seurat::DotPlot (e.g. col.min, col.max, dot.scale).
#' @return The ggplot object (invisibly).
dotplot_with_lines <- function(
    sobj,
    feature_blocks,
    assay,
    group_by,
    scale = TRUE,
    hide_zero_dots = TRUE,
    label_blocks = TRUE,
    cols_scaled = c("#2166AC", "grey85", "#B2182B"),
    cols_unscaled = c("grey85", "#B2182B"),
    colour_title = NULL,
    title = NULL,
    feature_label = NULL,
    group_label = NULL,
    label_size = 3,
    out_prefix = NULL,
    width = NULL,
    height = NULL,
    dpi = 200,
    ...
) {
  if (missing(assay)) stop("assay is required")
  if (missing(group_by)) stop("group_by is required")
  if (!is.list(feature_blocks) || is.null(names(feature_blocks)) || any(!nzchar(names(feature_blocks)))) {
    stop("feature_blocks must be a named list of character vectors")
  }

  # Keep features present in the assay; each feature once, in its first block.
  present <- rownames(sobj[[assay]])
  missing_feats <- setdiff(unique(unlist(feature_blocks)), present)
  if (length(missing_feats)) {
    message("Not in assay ", assay, ": ", paste(missing_feats, collapse = ", "))
  }
  seen <- character(0)
  blocks <- list()
  for (nm in names(feature_blocks)) {
    f <- intersect(unique(feature_blocks[[nm]]), present)
    dup <- intersect(f, seen)
    f <- setdiff(f, seen)
    lab <- nm
    if (length(dup)) lab <- paste0(nm, "\n(", paste(dup, collapse = ", "), " shown above)")
    if (length(f)) blocks[[lab]] <- f
    seen <- c(seen, f)
  }
  if (!length(blocks)) {
    warning("No features to plot")
    return(invisible(NULL))
  }
  features <- unname(unlist(blocks))
  sizes <- lengths(blocks)

  grp <- sobj[[group_by, drop = TRUE]]
  n_groups <- if (is.factor(grp)) nlevels(droplevels(grp)) else length(unique(grp))

  # Before coord_flip: geom_vline = between feature blocks, geom_hline = between groups.
  # Features are passed as rev(features), so blocks stack bottom-up in reverse order.
  yintlines <- head(cumsum(rev(sizes)) + 0.5, -1)
  xintlines <- head(seq_len(n_groups) + 0.5, -1)

  p <- DotPlot(
    sobj,
    features = rev(features),
    assay = assay,
    group.by = group_by,
    scale = scale,
    dot.min = if (hide_zero_dots) 1e-9 else 0,
    ...
  )
  if (length(yintlines)) {
    p <- p + geom_vline(xintercept = yintlines, linetype = "dotted", linewidth = 0.3, colour = "grey40")
  }
  if (length(xintlines)) {
    p <- p + geom_hline(yintercept = xintlines, linetype = "dotted", linewidth = 0.3, colour = "grey40")
  }

  right_margin <- 5.5
  if (label_blocks) {
    block_end <- cumsum(rev(sizes))
    block_mid <- block_end - (rev(sizes) - 1) / 2
    p <- p + annotate("text", x = block_mid, y = n_groups + 0.6, label = rev(names(blocks)),
                      hjust = 0, size = label_size, colour = "grey15", lineheight = 0.9)
    longest <- max(nchar(unlist(strsplit(names(blocks), "\n", fixed = TRUE))))
    right_margin <- 20 + longest * label_size * 1.9
  }
  p <- p + coord_flip(clip = "off")

  if (is.null(colour_title)) {
    colour_title <- if (scale) "Average expression\n(z-score across groups)" else "Average expression\n(unscaled)"
  }
  p <- suppressMessages(
    if (scale) {
      p + scale_colour_gradient2(low = cols_scaled[1], mid = cols_scaled[2], high = cols_scaled[3], midpoint = 0)
    } else {
      p + scale_colour_gradient(low = cols_unscaled[1], high = cols_unscaled[2])
    }
  )
  p <- p +
    guides(colour = guide_colourbar(title = colour_title, barwidth = unit(5, "cm")),
           size = guide_legend(title = "% expressed")) +
    labs(title = title, x = feature_label, y = group_label) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "bottom", legend.box = "vertical",
          legend.text = element_text(size = 8),
          plot.background = element_rect(fill = "white", colour = NA),
          plot.margin = margin(5.5, right_margin, 5.5, 5.5))

  if (!is.null(out_prefix)) {
    if (is.null(height)) height <- max(6, 0.24 * length(features) + 3)
    if (is.null(width)) width <- max(6, 3.5 + 0.5 * n_groups + right_margin / 72)
    ggsave(paste0(out_prefix, ".pdf"), p, width = width, height = height, bg = "white", limitsize = FALSE)
    ggsave(paste0(out_prefix, ".png"), p, width = width, height = height, dpi = dpi, bg = "white", limitsize = FALSE)
  }
  invisible(p)
}


#' Top-n marker DotPlot per cluster, with separator lines.
#'
#' Selects up to n markers per cluster (see prepare_top_markers) and draws them with
#' dotplot_with_lines(), one block per cluster in cluster order.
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
#' @param y_label Title of the feature axis (kept for backward compatibility).
#' @param out_prefix If set, save PDF and PNG to this path prefix.
#' @param width Plot width in inches (NULL: sized from the number of groups).
#' @param dpi PNG resolution.
#' @param return_plot Return ggplot object (invisible if FALSE and saved).
#' @param ... Passed to dotplot_with_lines(): scale, hide_zero_dots, label_blocks, cols_scaled,
#'   cols_unscaled, colour_title, label_size, height, and DotPlot arguments.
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
    width = NULL,
    dpi = 150,
    return_plot = TRUE,
    ...
) {
  if (missing(assay)) stop("assay is required")
  if (missing(group_by)) stop("group_by is required")

  ct_levels <- levels(sobj[[group_by, drop = TRUE]])
  if (is.null(ct_levels)) ct_levels <- sort(unique(as.character(sobj[[group_by, drop = TRUE]])))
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

  top <- top[!is.na(top$cluster), , drop = FALSE]
  blocks <- split(top[[feature_col]], droplevels(top$cluster))

  p <- dotplot_with_lines(
    sobj = sobj,
    feature_blocks = blocks,
    assay = assay,
    group_by = group_by,
    title = title,
    feature_label = y_label,
    group_label = group_by,
    out_prefix = out_prefix,
    width = width,
    dpi = dpi,
    ...
  )

  if (return_plot) invisible(p) else invisible(NULL)
}
