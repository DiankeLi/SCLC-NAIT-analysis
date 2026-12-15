# Paired B-cell and plasma-cell abundance

make_paired_abundance_plots <- function(meta.sclc, show_p_values = FALSE) {
  suppressPackageStartupMessages({
    library(ggplot2)
    library(ggpubr)
    library(dplyr)
    library(cowplot)
  })

  box_fill_colors <- c(
    "TN"     = "#FFCAC8",
    "ICT_NR" = "#C0EEE4",
    "ICT_R"  = "#C7E8CA"
  )

  point_colors <- c(
    "TN"     = "#EA5455",
    "ICT_NR" = "#3795BD",
    "ICT_R"  = "#609966"
  )

  my_comparisons_TN_ICT_NR <- list(c("TN", "ICT_NR"))
  my_comparisons_TN_ICT_R  <- list(c("TN", "ICT_R"))

  plot_list <- list()
  n <- 0

  for (ct in unique(meta.sclc$celltype)) {
    celltype_df <- meta.sclc %>%
      filter(celltype == ct)

    df_nr <- celltype_df %>%
      filter(group %in% c("TN", "ICT_NR")) %>%
      droplevels()

    pair_patients_nr <- df_nr %>%
      group_by(patient) %>%
      summarise(n_groups = n_distinct(group), .groups = "drop") %>%
      filter(n_groups == 2) %>%
      pull(patient)

    df_nr <- df_nr %>%
      filter(patient %in% pair_patients_nr) %>%
      arrange(group, patient)

    if (length(pair_patients_nr) >= 1) {
      p_nr <- ggplot(df_nr, aes(x = group, y = proportion)) +
        geom_line(aes(group = patient),
                  color = "lightgray",
                  linewidth = 0.8) +
        geom_boxplot(aes(fill = group),
                     width = 0.5,
                     linewidth = 1,
                     outlier.shape = NA) +
        geom_jitter(aes(color = group),
                    position = position_jitter(width = 0.15, height = 0),
                    size = 3,
                    alpha = 0.85) +
        scale_fill_manual(values = box_fill_colors[c("TN", "ICT_NR")],
                          name = "Group") +
        scale_color_manual(values = point_colors[c("TN", "ICT_NR")],
                           name = "Group") +
        labs(
          title = paste0(ct),
          x = NULL,
          y = "Cell Fraction (%)"
        ) +
        theme_classic() +
        theme(
          plot.title = element_text(hjust = 0.5, size = 12, face = "bold"),
          axis.text  = element_text(size = 10, color = "black"),
          axis.title = element_text(size = 10)
        )

      if (show_p_values) {
        p_nr <- p_nr + stat_compare_means(
          comparisons = my_comparisons_TN_ICT_NR,
          method = "wilcox.test",
          paired = TRUE,
          label = "p.format"
        )
      }

      n <- n + 1
      plot_list[[n]] <- p_nr
      names(plot_list)[n] <- paste0(gsub("[^a-zA-Z0-9_]", "_", ct), "_TN_vs_ICT_NR")
    }

    df_r <- celltype_df %>%
      filter(group %in% c("TN", "ICT_R")) %>%
      droplevels()

    pair_patients_r <- df_r %>%
      group_by(patient) %>%
      summarise(n_groups = n_distinct(group), .groups = "drop") %>%
      filter(n_groups == 2) %>%
      pull(patient)

    df_r <- df_r %>%
      filter(patient %in% pair_patients_r) %>%
      arrange(group, patient)

    if (length(pair_patients_r) >= 1) {
      p_r <- ggplot(df_r, aes(x = group, y = proportion)) +
        geom_line(aes(group = patient),
                  color = "lightgray",
                  linewidth = 0.8) +
        geom_boxplot(aes(fill = group),
                     width = 0.5,
                     linewidth = 1,
                     outlier.shape = NA) +
        geom_jitter(aes(color = group),
                    position = position_jitter(width = 0.15, height = 0),
                    size = 3,
                    alpha = 0.85) +
        scale_fill_manual(values = box_fill_colors[c("TN", "ICT_R")],
                          name = "Group") +
        scale_color_manual(values = point_colors[c("TN", "ICT_R")],
                           name = "Group") +
        labs(
          title = paste0(ct),
          x = NULL,
          y = "Cell Fraction (%)"
        ) +
        theme_classic() +
        theme(
          plot.title = element_text(hjust = 0.5, size = 12, face = "bold"),
          axis.text  = element_text(size = 10, color = "black"),
          axis.title = element_text(size = 10)
        )

      if (show_p_values) {
        p_r <- p_r + stat_compare_means(
          comparisons = my_comparisons_TN_ICT_R,
          method = "wilcox.test",
          paired = TRUE,
          label = "p.format"
        )
      }

      n <- n + 1
      plot_list[[n]] <- p_r
      names(plot_list)[n] <- paste0(gsub("[^a-zA-Z0-9_]", "_", ct), "_TN_vs_ICT_R")
    }
  }

  if (length(plot_list) == 0) {
    stop("No plots generated. Please check meta.sclc and grouping.")
  }

  dummy_df <- data.frame(
    group = factor(c("TN", "ICT_NR", "ICT_R"),
                   levels = c("TN", "ICT_NR", "ICT_R")),
    y = c(1, 1, 1)
  )

  legend_plot <- ggplot(dummy_df, aes(x = group, y = y)) +
    geom_boxplot(aes(fill = group)) +
    geom_point(aes(color = group), position = position_dodge(width = 0.5)) +
    scale_fill_manual(values = box_fill_colors, name = "Group") +
    scale_color_manual(values = point_colors, name = "Group") +
    theme_void() +
    theme(
      legend.position = "right",
      legend.title = element_text(size = 10),
      legend.text  = element_text(size = 9)
    )

  legend <- cowplot::get_legend(legend_plot)

  plot_list_noleg <- lapply(
    plot_list,
    function(p) {
      p +
        theme(
          axis.title.x = element_blank(),
          axis.text.x  = element_blank(),
          axis.ticks.x = element_blank(),
          legend.position = "none"
        )
    }
  )

  list(plots = plot_list_noleg, legend = legend)
}
