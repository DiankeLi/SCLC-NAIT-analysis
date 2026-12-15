# Tumor TF and regulon plots

SCLC_ROOT <- normalizePath(Sys.getenv("SCLC_PROJECT_DIR", "."), mustWork = TRUE)

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(tibble); library(ggplot2); library(ggrepel)
  library(ComplexHeatmap); library(circlize); library(grid); library(cowplot)
})

analysis_root <- file.path(SCLC_ROOT, "analysis/tumor_analysis_20260923")
figure_dir <- file.path(analysis_root, "figures")
table_dir <- file.path(analysis_root, "tables")
run_suffix <- "top8"
group_levels <- c("TN", "Post_ICT")
group_cols <- c(TN = "#77B6E0", Post_ICT = "#D62728")
group_labels <- c(TN = "TN", Post_ICT = "Post-ICT")
top_n <- 8L
rss_display_n <- 20L

export_figure <- function(stem, width, height, draw) {
  draw_once <- function(open_device) {
    open_device()
    on.exit(grDevices::dev.off(), add = TRUE)
    if (is.function(draw)) draw() else print(draw)
  }
  stem <- file.path(figure_dir, paste0(stem, "_", run_suffix))
  draw_once(function() grDevices::cairo_pdf(paste0(stem, ".pdf"), width = width, height = height, family = "Arial"))
}

read_sample_matrix <- function(path, id_column) {
  x <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  if (!id_column %in% colnames(x)) stop("Missing ID column in ", path, ": ", id_column)
  ids <- x[[id_column]]
  x[[id_column]] <- NULL
  out <- as.matrix(x)
  storage.mode(out) <- "numeric"
  rownames(out) <- ids
  out
}

main <- function() {
  required <- c(
    file.path(table_dir, "RSS_scores_TN_vs_Post_ICT_top8.csv"),
    file.path(table_dir, "RSS_top_regulons_per_group_top8.csv"),
    file.path(table_dir, "RSS_top_regulon_sample_mean_AUCell_TN_Post_ICT_top8.csv"),
    file.path(table_dir, "RSS_top_TF_sample_mean_expression_TN_Post_ICT_top8.csv"),
    file.path(table_dir, "RSS_top_TF_expression_sample_level_statistics_top8.csv"),
    file.path(table_dir, "CEBPD_regulon_sample_mean_AUCell_TN_Post_ICT_top8.csv"),
    file.path(table_dir, "CEBPD_expression_and_regulon_activity_statistics_top8.csv"),
    file.path(table_dir, "sample_metadata_TN_Post_ICT_top8.csv")
  )
  if (!all(file.exists(required))) stop("Missing one or more top8 source tables: ", paste(required[!file.exists(required)], collapse = "; "))
  sample_info <- read.csv(file.path(table_dir, "sample_metadata_TN_Post_ICT_top8.csv"), stringsAsFactors = FALSE)
  sample_info$Group <- factor(sample_info$Group, levels = group_levels)
  if (anyNA(sample_info$Group) || anyDuplicated(sample_info$sample)) stop("Sample metadata has an invalid group or duplicate sample ID.")
  sample_order <- sample_info$sample
  auc_sample <- read_sample_matrix(file.path(table_dir, "RSS_top_regulon_sample_mean_AUCell_TN_Post_ICT_top8.csv"), "Regulon")
  expr_sample <- read_sample_matrix(file.path(table_dir, "RSS_top_TF_sample_mean_expression_TN_Post_ICT_top8.csv"), "TF")
  if (!identical(colnames(auc_sample), sample_order) || !identical(colnames(expr_sample), sample_order)) stop("Sample order differs across saved source tables.")
  heatmap_regulons <- rownames(auc_sample)
  heatmap_tf_genes <- rownames(expr_sample)
  if (!identical(sub("\\(\\+\\)$", "", heatmap_regulons), heatmap_tf_genes)) stop("Regulon and TF expression rows do not match.")
  top_table <- read.csv(file.path(table_dir, "RSS_top_regulons_per_group_top8.csv"), stringsAsFactors = FALSE)
  top_counts <- table(factor(top_table$Group, levels = group_levels))
  if (any(top_counts != top_n) || !("CEBPD(+)" %in% top_table$Regulon[top_table$Group == "Post_ICT"])) stop("Top8 selection does not meet the per-group count or CEBPD requirement.")

  zscore_rows <- function(x) { z <- t(scale(t(x), center = TRUE, scale = TRUE)); z[!is.finite(z)] <- 0; z }
  auc_z <- zscore_rows(auc_sample)
  expr_z <- zscore_rows(expr_sample[heatmap_tf_genes, , drop = FALSE])

  z_lim <- 1.25
  auc_z[auc_z > z_lim] <- z_lim; auc_z[auc_z < -z_lim] <- -z_lim
  expr_z[expr_z > z_lim] <- z_lim; expr_z[expr_z < -z_lim] <- -z_lim
  order_in_group <- function(mat_group) {
    if (ncol(mat_group) <= 1L) return(seq_len(ncol(mat_group)))
    stats::hclust(stats::dist(t(mat_group)), method = "average")$order
  }
  group_index <- lapply(group_levels, function(g) which(as.character(sample_info$Group) == g))
  names(group_index) <- group_levels
  group_order <- lapply(group_levels, function(g) {
    idx <- group_index[[g]]
    idx[order_in_group(auc_z[, sample_info$sample[idx], drop = FALSE])]
  })
  names(group_order) <- group_levels
  left_idx <- unlist(group_order[group_levels], use.names = FALSE)
  right_levels <- rev(group_levels)
  right_idx <- unlist(group_order[right_levels], use.names = FALSE)
  left_samples <- sample_info$sample[left_idx]
  right_samples <- sample_info$sample[right_idx]
  left_group <- factor(as.character(sample_info$Group[left_idx]), levels = group_levels)
  right_group <- factor(as.character(sample_info$Group[right_idx]), levels = right_levels)
  heatmap_group_cols <- c(TN = "grey60", Post_ICT = "#E41A1C")
  ha_col_left <- ComplexHeatmap::HeatmapAnnotation(
    Treatment = left_group, col = list(Treatment = heatmap_group_cols),
    annotation_name_side = "right", border = FALSE,
    simple_anno_size = grid::unit(3, "mm"))
  ha_col_right <- ComplexHeatmap::HeatmapAnnotation(
    Treatment = right_group, col = list(Treatment = heatmap_group_cols),
    annotation_name_side = "right", border = FALSE,
    simple_anno_size = grid::unit(3, "mm"))
  heat_colors <- circlize::colorRamp2(c(-z_lim, 0, z_lim), c("#9BB7D4", "#FFFFFF", "#B573C6"))
  row_hc <- stats::hclust(stats::dist(auc_z), method = "complete")
  row_order <- row_hc$order
  ht_auc <- ComplexHeatmap::Heatmap(
    auc_z[, left_samples, drop = FALSE], name = "Regulon\nz-score", col = heat_colors,
    top_annotation = ha_col_left, column_split = left_group, cluster_columns = FALSE,
    cluster_rows = row_hc, show_column_names = FALSE, show_row_names = TRUE,
    row_labels = heatmap_regulons, row_names_side = "left",
    row_names_gp = grid::gpar(fontsize = 7, fontfamily = "Arial"),
    column_title = "Samples (TN \u2192 Post-ICT)", column_title_side = "bottom",
    column_title_gp = grid::gpar(fontsize = 8, fontfamily = "Arial"),
    heatmap_legend_param = list(title = "Regulon\nz-score", at = c(-1.25, 0, 1.25)),
    use_raster = TRUE, raster_quality = 2)
  ht_expr <- ComplexHeatmap::Heatmap(
    expr_z[heatmap_tf_genes, right_samples, drop = FALSE],
    name = "TF\nz-score", col = heat_colors, top_annotation = ha_col_right,
    column_split = right_group, cluster_columns = FALSE, cluster_rows = FALSE,
    row_order = row_order, show_column_names = FALSE,
    show_row_names = TRUE, row_names_side = "right",
    row_names_gp = grid::gpar(fontsize = 7, fontfamily = "Arial"),
    column_title = "Samples (Post-ICT \u2192 TN)", column_title_side = "bottom",
    column_title_gp = grid::gpar(fontsize = 8, fontfamily = "Arial"),
    heatmap_legend_param = list(title = "TF\nz-score", at = c(-1.25, 0, 1.25)),
    use_raster = TRUE, raster_quality = 2)
  draw_heatmap <- function() ComplexHeatmap::draw(ht_auc + ht_expr)
  export_figure("Figure5A_TF_dual_heatmap_TN_vs_Post_ICT", 16, 3.8, draw_heatmap)

  cebpd_auc_df <- read.csv(file.path(table_dir, "CEBPD_regulon_sample_mean_AUCell_TN_Post_ICT_top8.csv"), stringsAsFactors = FALSE)
  cebpd_auc_sample <- setNames(cebpd_auc_df$CEBPD_positive_regulon_AUCell, cebpd_auc_df$Sample)
  cebpd_stats <- read.csv(file.path(table_dir, "CEBPD_expression_and_regulon_activity_statistics_top8.csv"), stringsAsFactors = FALSE)
  p_expr <- cebpd_stats$p_value[cebpd_stats$Metric == "CEBPD normalized expression"]
  p_auc <- cebpd_stats$p_value[cebpd_stats$Metric == "CEBPD(+) AUCell activity"]
  make_sample_boxplot <- function(values, ylabel, panel_tag, p_value, outfile_stem) {
    plot_df <- data.frame(Sample = sample_info$sample, Group = sample_info$Group,
      Value = as.numeric(values[sample_info$sample]))
    ns <- as.integer(table(factor(sample_info$Group, levels = group_levels)))
    x_labels <- setNames(paste0(group_labels[group_levels], "\n(n=", ns, ")"), group_levels)
    p_label <- paste0("Wilcoxon p = ", format.pval(p_value, digits = 2, eps = 1e-4))
    p <- ggplot(plot_df, aes(Group, Value, color = Group)) + geom_boxplot(width = 0.52, outlier.shape = NA, linewidth = 0.45) +
      geom_jitter(width = 0.11, size = 1.8, alpha = 0.8) + scale_color_manual(values = group_cols, breaks = group_levels, labels = group_labels) +
      scale_x_discrete(labels = x_labels) + scale_y_continuous(expand = expansion(mult = c(0.05, 0.20))) +
      annotate("text", x = 0.62, y = Inf, label = panel_tag, hjust = 0, vjust = 1.3,
        fontface = "bold", size = 4.2) +
      annotate("text", x = 1.5, y = Inf, label = p_label, vjust = 1.35, size = 3.2) +
      labs(x = NULL, y = ylabel) + theme_classic(base_size = 11, base_family = "Arial") +
      theme(legend.position = "none", aspect.ratio = 1.5,
        plot.margin = margin(10, 8, 8, 10, unit = "pt"))
    export_figure(outfile_stem, 3.6, 5.4, p)
  }
  make_sample_boxplot(expr_sample["CEBPD", ], "Mean log-normalized CEBPD expression", "B", p_expr, "Figure5B_CEBPD_expression_TN_vs_Post_ICT")
  make_sample_boxplot(cebpd_auc_sample, "Mean CEBPD(+) AUCell score", "B", p_auc, "Figure5B_CEBPD_regulon_activity_TN_vs_Post_ICT")
  rss_df <- read.csv(file.path(table_dir, "RSS_scores_TN_vs_Post_ICT_top8.csv"), check.names = FALSE, stringsAsFactors = FALSE)
  rss_long_raw <- rss_df %>% pivot_longer(cols = all_of(group_levels), names_to = "Group", values_to = "RSS")
  missing_rss <- rss_long_raw %>% group_by(Group) %>% summarize(Missing = sum(!is.finite(RSS)), .groups = "drop")
  rss_long <- rss_long_raw %>% filter(is.finite(RSS)) %>% mutate(Group = factor(Group, levels = group_levels)) %>%
    group_by(Group) %>% arrange(desc(RSS), .by_group = TRUE) %>% mutate(Rank = row_number()) %>% ungroup()
  rss_display <- rss_long %>% filter(Rank <= rss_display_n)
  rss_marked <- rss_long %>% group_by(Group) %>% slice_head(n = top_n) %>% ungroup() %>%
    mutate(TF = sub("\\(\\+\\)$", "", Regulon))
  if (!setequal(paste(as.character(rss_marked$Group), rss_marked$Regulon),
                paste(top_table$Group, top_table$Regulon))) stop("The top-eight RSS points differ from the saved TF selection table.")
  rss_plots <- lapply(group_levels, function(g) {
    dat <- rss_display %>% filter(Group == g)
    marked <- rss_marked %>% filter(Group == g)
    ggplot(dat, aes(Rank, RSS)) +
      geom_point(size = 2.5, shape = 16, color = "#1F77B4", alpha = 0.4) +
      geom_point(data = marked, size = 2.5, shape = 16, color = "#DC050C") +
      ggrepel::geom_text_repel(data = marked, aes(label = TF), color = "black", size = 3.0,
        fontface = "italic", max.overlaps = Inf, min.segment.length = 0,
        box.padding = 0.4, point.padding = 0.35, segment.color = "black", segment.size = 0.2,
        force = 0.8, force_pull = 0.5, nudge_x = 0.15, direction = "both", seed = 2026) +
      theme_bw() +
      theme(axis.title = element_text(colour = "black", size = 10),
        axis.text = element_text(colour = "black", size = 8),
        axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        plot.title = element_text(size = 11, hjust = 0.5)) +
      labs(x = "Regulons Rank", y = "Specificity Score", title = group_labels[[g]])
  })
  names(rss_plots) <- group_levels
  rss_combined <- cowplot::plot_grid(plotlist = rss_plots, ncol = 2,
    labels = c("(a)", "(b)"), label_size = 12, label_fontface = "bold",
    hjust = 0, vjust = 1.1, scale = 0.95)
  rss_title <- cowplot::ggdraw() + cowplot::draw_label(
    "Transcription Factor Regulon Specificity Scores", fontface = "bold", size = 14, hjust = 0.5)
  p_rss <- cowplot::plot_grid(rss_title, rss_combined, ncol = 1, rel_heights = c(0.1, 0.9))
  export_figure("FigureS12A_RSS_rank_TN_vs_Post_ICT", 8, 5, p_rss)

  stats_expr <- read.csv(file.path(table_dir, "RSS_top_TF_expression_sample_level_statistics_top8.csv"), stringsAsFactors = FALSE)
  expr_long <- as.data.frame(t(expr_sample[heatmap_tf_genes, sample_info$sample, drop = FALSE])) %>% rownames_to_column("Sample") %>%
    pivot_longer(cols = all_of(heatmap_tf_genes), names_to = "TF", values_to = "MeanLogExpression") %>%
    left_join(data.frame(sample = sample_info$sample, Group = as.character(sample_info$Group)), by = c("Sample" = "sample")) %>%
    mutate(Group = factor(Group, levels = group_levels), TF = factor(TF, levels = heatmap_tf_genes))
  facet_labels <- setNames(paste0(stats_expr$TF, "\nBH p = ", format.pval(stats_expr$FDR_BH, digits = 2, eps = 1e-4)), stats_expr$TF)
  p_expr <- ggplot(expr_long, aes(Group, MeanLogExpression, color = Group)) + geom_boxplot(width = 0.55, outlier.shape = NA, linewidth = 0.35) +
    geom_jitter(width = 0.10, size = 0.8, alpha = 0.75) + facet_wrap(~TF, scales = "free_y", ncol = 4,
      labeller = labeller(TF = as_labeller(facet_labels))) + scale_y_continuous(expand = expansion(mult = c(0.05, 0.10))) +
    scale_x_discrete(labels = group_labels) + scale_color_manual(values = group_cols, breaks = group_levels, labels = group_labels) +
    labs(x = NULL, y = "Sample mean log-normalized expression") + theme_classic(base_size = 9, base_family = "Arial") +
    theme(legend.position = "none", aspect.ratio = 1.5, panel.spacing = grid::unit(1.5, "mm"),
      strip.background = element_blank(), strip.text = element_text(face = "bold", size = 7.5),
      axis.text.x = element_text(size = 7))
  export_figure("FigureS12B_TF_expression_TN_vs_Post_ICT", 8, 12, p_expr)
}
main()
