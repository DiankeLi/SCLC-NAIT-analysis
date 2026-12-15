# Bulk AhR–lymphocyte signature correlations

SCLC_ROOT <- normalizePath(Sys.getenv("SCLC_PROJECT_DIR", "."), mustWork = TRUE)

source_path_01 <- file.path(SCLC_ROOT, "data_input/IDO1_IL4I1_Related.gmt")
source_path_02 <- file.path(SCLC_ROOT, "local_analysis/rnaseq_sclc/ahr_cor_res")
source_path_03 <- file.path(SCLC_ROOT, "data_input/b_functions.gmt")

library(tidyverse)

imp133 <- readRDS('./dtmp/imp133.rds')
nature <- readRDS('./dtmp/nature2015.rds')
cell <- readRDS('./dtmp/ourcell.rds')

cohorts_list <- list(
  "imp133" = imp133,
  "nature" = nature,
  "cell" = cell
)

library(GSVA)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpubr)
library(patchwork)

my_cohorts <- c("imp133", "nature", "cell")

my_colors <- c("imp133" = "#FFB5B5", "nature" = "#FFE6A7", "cell" = "#B5D5FF")

text_colors <- c("imp133" = "#D85A5A", "nature" = "#D49A00", "cell" = "#4A86E8")

read_gmt <- function(file) {
  lines <- readLines(file)
  gmt_list <- list()
  for (l in lines) {
    if (trimws(l) == "") next
    parts <- strsplit(l, "\t")[[1]]
    name <- parts[1]
    genes <- parts[3:length(parts)]
    gmt_list[[name]] <- genes[genes != "" & !is.na(genes)]
  }
  return(gmt_list)
}

gmt_file <- source_path_01
sig_list <- read_gmt(gmt_file)
original_sig_names <- names(sig_list)

sig_list[["T_NK_Exhaustion"]] <- c('TOX','BATF','CTLA4','PDCD1','TNFRSF18','TNFRSF9',
                                   'BTLA','PRDM1','TIGIT','LAG3','CD101','CD38',
                                   'HAVCR2','ENTPD1','ITGAE','ETV1','ETV7','LAYN',
                                   'CXCL13','KIR2DL4')

sig_list[["T_NK_Cytotoxicity"]] <- c("GZMA","GZMB","GZMH","GZMK","GZMM","GNLY",
                                     "IFNG","NKG7","PRF1","TNF")

names(sig_list) <- make.names(names(sig_list))
valid_original_sig_names <- make.names(original_sig_names)

ssgsea_results_list <- lapply(names(cohorts_list), function(cohort_name) {
  expr_mat <- cohorts_list[[cohort_name]]

  if (!is.matrix(expr_mat)) expr_mat <- as.matrix(expr_mat)

  all_na_rows <- rowSums(is.na(expr_mat)) == ncol(expr_mat)
  if (any(all_na_rows)) {
    expr_mat <- expr_mat[!all_na_rows, , drop = FALSE]
  }
  expr_mat[is.na(expr_mat)] <- 0

  ssgsea_res <- gsva(expr_mat, sig_list, method = "ssgsea", verbose = FALSE)

  df <- as.data.frame(t(ssgsea_res))
  df$Cohort <- cohort_name
  df$Sample <- rownames(df)
  return(df)
})

all_cohorts_df <- bind_rows(ssgsea_results_list)

out_dir <- source_path_02
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

calc_cor_table <- function(df, sigs, target) {
  skeleton <- expand.grid(Signature = sigs, Cohort = my_cohorts, stringsAsFactors = FALSE)

  cor_res <- df %>%
    select(Cohort, all_of(sigs), all_of(target)) %>%
    pivot_longer(cols = all_of(sigs), names_to = "Signature", values_to = "Score") %>%
    filter(!is.na(Score) & !is.na(.data[[target]])) %>%
    group_by(Signature, Cohort) %>%
    summarise(
      n_valid = n(),
      sd_score = sd(Score, na.rm = TRUE),
      sd_target = sd(.data[[target]], na.rm = TRUE),
      R = if (n_valid >= 3 && !is.na(sd_score) && sd_score > 0 && !is.na(sd_target) && sd_target > 0) {
        cor(Score, .data[[target]], method = "spearman")
      } else { NA_real_ },
      P = if (n_valid >= 3 && !is.na(sd_score) && sd_score > 0 && !is.na(sd_target) && sd_target > 0) {
        cor.test(Score, .data[[target]], method = "spearman", exact = FALSE)$p.value
      } else { NA_real_ },
      .groups = "drop"
    ) %>%
    select(Signature, Cohort, R, P)

  final_tbl <- skeleton %>%
    left_join(cor_res, by = c("Signature", "Cohort")) %>%
    pivot_wider(names_from = Cohort, values_from = c(R, P), names_glue = "{Cohort}_{.value}") %>%
    mutate(Signature = original_sig_names[match(Signature, valid_original_sig_names)])

  return(final_tbl)
}

exh_table <- calc_cor_table(all_cohorts_df, valid_original_sig_names, "T_NK_Exhaustion")
write.csv(exh_table, file.path(out_dir, "Correlation_Stats_Exhaustion.csv"), row.names = FALSE)

robust_scale <- function(x) {
  if (all(is.na(x))) return(x)
  if (sd(x, na.rm = TRUE) == 0) return(rep(0, length(x)))
  return(as.numeric(scale(x)))
}

plot_cohorts_df <- all_cohorts_df %>%
  group_by(Cohort) %>%
  mutate(across(c(all_of(valid_original_sig_names), "T_NK_Exhaustion", "T_NK_Cytotoxicity"), robust_scale)) %>%
  ungroup()

plot_correlation_by_cohort <- function(data, x_sig, y_func, title_prefix) {

  plot_data <- data[!is.na(data[[x_sig]]) & !is.na(data[[y_func]]), ]
  short_title <- ifelse(nchar(x_sig) > 40, paste0(substr(x_sig, 1, 40), "..."), x_sig)

  p <- ggplot(plot_data, aes(x = .data[[x_sig]], y = .data[[y_func]])) +

    geom_point(aes(color = Cohort), shape = 16, alpha = 0.6, size = 2) +

    geom_smooth(aes(color = Cohort), method = "lm", se = FALSE, linewidth = 0.9, show.legend = FALSE) +

    stat_cor(aes(color = Cohort), method = "spearman", label.x.npc = "left", label.y.npc = "top",
             show.legend = FALSE, size = 5, fontface = "bold") +
    scale_fill_manual(values = my_colors, limits = my_cohorts, drop = FALSE) +
    scale_color_manual(values = text_colors, limits = my_cohorts, drop = FALSE) +
    theme_bw() +
    labs(
      title = short_title,
      x = "Scaled Module Score (Z-score)",
      y = paste0("Scaled ", title_prefix, " Score"),
      fill = "Cohort"
    ) +
    theme(
      plot.title = element_text(size = 9, face = "bold", hjust = 0.5),
      axis.title = element_text(size = 10, face = "bold"),
      legend.position = "none",
      plot.margin = margin(t = 15, r = 5, b = 5, l = 5)
    )
  return(p)
}

exh_plot_list <- list()

for (i in which(valid_original_sig_names %in% make.names(c("Opitz_AHR_activation_signature", "AhR_Extended_Immune_Tumor")))) {
  sig <- valid_original_sig_names[i]
  raw_name <- original_sig_names[i]

  exh_plot_list[[sig]] <- plot_correlation_by_cohort(plot_cohorts_df, sig, "T_NK_Exhaustion", "Exhaustion") +
    ggtitle(ifelse(nchar(raw_name) > 40, paste0(substr(raw_name, 1, 40), "..."), raw_name))

}

library(ggpubr)

n_rows <- ceiling(length(exh_plot_list) / 3)

final_exh_plot <- ggarrange(
  plotlist = exh_plot_list,
  ncol = 3,
  nrow = n_rows,
  common.legend = TRUE,
  legend = "bottom"
)

pdf_width <- 12
pdf_height <- n_rows * 4.33

ggsave(filename = file.path(out_dir, "Correlation_AhR_vs_Exhaustion_selected.pdf"),
       plot = final_exh_plot, width = pdf_width, height = pdf_height, limitsize = FALSE)

b_gmt_file <- source_path_03
b_sig_list <- read_gmt(b_gmt_file)

new_b_sigs <- list(
  B_Exhaustion_Inhibitory = c("FCRL4","FCRL5","FCGR2B","CD22","SIGLEC6",
                              "LILRB1","LILRB2","LAIR1","CD72","PDCD1",
                              "HAVCR2","BTLA","PTEN","SOCS3"),
  B_Regulatory_Breg = c("IL10","IL10RA","TGFB1","CD1D","EBI3","IL12A",
                        "CD5","CD24A","CD24B","CR2","ENTPD1","NT5E","HAVCR1")
)

b_sig_list <- c(b_sig_list, new_b_sigs)

b_original_sig_names <- names(b_sig_list)
names(b_sig_list) <- make.names(names(b_sig_list))
b_valid_sig_names <- names(b_sig_list)

b_extended_ssgsea_list <- lapply(names(cohorts_list), function(cohort_name) {
  expr_mat <- cohorts_list[[cohort_name]]
  if (!is.matrix(expr_mat)) expr_mat <- as.matrix(expr_mat)

  all_na_rows <- rowSums(is.na(expr_mat)) == ncol(expr_mat)
  if (any(all_na_rows)) expr_mat <- expr_mat[!all_na_rows, , drop = FALSE]
  expr_mat[is.na(expr_mat)] <- 0

  res <- gsva(expr_mat, b_sig_list, method = "ssgsea", verbose = FALSE)
  df <- as.data.frame(t(res))
  df$Cohort <- cohort_name
  df$Sample <- rownames(df)
  return(df)
})

b_extended_scores_df <- bind_rows(b_extended_ssgsea_list)

if(!exists("robust_scale")){
  robust_scale <- function(x) {
    if (all(is.na(x))) return(x)
    if (sd(x, na.rm = TRUE) == 0) return(rep(0, length(x)))
    return(as.numeric(scale(x)))
  }
}

plot_cohorts_df_b_ext <- plot_cohorts_df %>%
  left_join(b_extended_scores_df, by = c("Sample", "Cohort")) %>%
  group_by(Cohort) %>%
  mutate(

    across(all_of(b_valid_sig_names), robust_scale)
  ) %>%
  ungroup()

target_x_list_raw <- c("Opitz_AHR_activation_signature", "AhR_Extended_Immune_Tumor")

target_x_list <- make.names(target_x_list_raw)
target_y_list <- "B_Exhaustion_Inhibitory"

b_ext_plot_list <- list()

for (y_sig in target_y_list) {
  for (x_sig in target_x_list) {

    raw_x_name <- original_sig_names[match(x_sig, valid_original_sig_names)]
    if(is.na(raw_x_name)) raw_x_name <- target_x_list_raw[match(x_sig, target_x_list)]
    if(is.na(raw_x_name)) raw_x_name <- x_sig
    short_x_title <- ifelse(nchar(raw_x_name) > 40, paste0(substr(raw_x_name, 1, 40), "..."), raw_x_name)

    raw_y_name <- b_original_sig_names[match(y_sig, b_valid_sig_names)]
    if(is.na(raw_y_name)) raw_y_name <- y_sig
    short_y_title <- ifelse(nchar(raw_y_name) > 35, paste0(substr(raw_y_name, 1, 35), "..."), raw_y_name)

    plot_data <- plot_cohorts_df_b_ext[!is.na(plot_cohorts_df_b_ext[[x_sig]]) & !is.na(plot_cohorts_df_b_ext[[y_sig]]), ]

    p <- ggplot(plot_data, aes(x = .data[[x_sig]], y = .data[[y_sig]])) +
      geom_point(aes(color = Cohort), shape = 16, alpha = 0.6, size = 2) +
      geom_smooth(aes(color = Cohort), method = "lm", se = FALSE, linewidth = 1.2, show.legend = FALSE) +
      stat_cor(aes(color = Cohort), method = "spearman", label.x.npc = "left", label.y.npc = "top",
               show.legend = FALSE, size = 4.5, fontface = "bold") +
      scale_color_manual(values = text_colors, limits = my_cohorts, drop = FALSE) +
      theme_classic() +
      labs(
        title = paste0(short_x_title, "\nvs ", short_y_title),
        x = "Scaled Signal (Z-score)",
        y = "Scaled B Cell Feature",
        color = "Cohort"
      ) +
      theme(
        plot.title = element_text(size = 10, face = "bold", hjust = 0.5, color = "black"),
        axis.title = element_text(size = 11, face = "bold", color = "black"),
        axis.text = element_text(size = 10, color = "black"),
        axis.line = element_line(color = "black", linewidth = 0.7),
        axis.ticks = element_line(color = "black", linewidth = 0.7),
        legend.position = "none",
        plot.margin = margin(t = 15, r = 15, b = 5, l = 5)
      )

    plot_name <- paste(y_sig, x_sig, sep = "_vs_")
    b_ext_plot_list[[plot_name]] <- p
  }
}

num_cols <- length(target_x_list)
num_rows <- length(target_y_list)

final_b_ext_plot <- ggarrange(
  plotlist = b_ext_plot_list,
  ncol = num_cols,
  nrow = num_rows,
  common.legend = TRUE,
  legend = "bottom"
)

pdf_width <- 24
pdf_height <- num_rows * 4.3

ggsave(filename = file.path(out_dir, "Correlation_AhR_vs_B_inhibitory_selected.pdf"),
       plot = final_b_ext_plot, width = pdf_width, height = pdf_height, limitsize = FALSE)
