# p62-related stress-program scores

SCLC_ROOT <- normalizePath(Sys.getenv("SCLC_PROJECT_DIR", "."), mustWork = TRUE)

source_path_01 <- file.path(SCLC_ROOT, "data_out/tumor_new/17.progeny_scores_seu.qs")
source_path_02 <- file.path(SCLC_ROOT, "data_out/tumor_new/14.sclc_tumor.qs")
source_path_03 <- file.path(SCLC_ROOT, "data_input/p62_downstream.gmt")

options(stringsAsFactors = FALSE)
set.seed(2013)

suppressPackageStartupMessages({
  library(Seurat)
  library(qs)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(pheatmap)
  library(GSEABase)
  library(ggpubr)
})

analysis_root <- file.path(SCLC_ROOT, "analysis/tumor_analysis_20260924_p62_new_group3")
figure_dir <- file.path(analysis_root, "figures")
table_dir <- file.path(analysis_root, "tables")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

input_progeny <- source_path_01
input_raw <- source_path_02
gmt_file <- source_path_03

if (file.exists(input_progeny)) {
  rna <- qread(input_progeny, nthreads = 8)
} else {
  rna <- qread(input_raw, nthreads = 8)
  rna <- subset(rna, subset = sample != "LSY210831" & Resp != "PD-recurrence")
  rna <- progeny::progeny(rna, scale = FALSE, organism = "Human", top = 500,
                 perm = 1, return_assay = TRUE)
  rna <- ScaleData(rna, assay = "progeny")
}

required_meta <- c("sample", "Treatment", "Resp")
missing_meta <- setdiff(required_meta, colnames(rna@meta.data))
if (length(missing_meta) > 0) {
  stop("Missing metadata columns: ", paste(missing_meta, collapse = ", "))
}

rna <- subset(
  rna,
  subset = sample != "LSY210831" &
           Resp != "PD-recurrence" &
           Treatment %in% c("TN", "Combined")
)
rna$celltype <- factor(as.character(rna$Treatment),
                       levels = c("TN", "Combined"))
if (anyNA(rna$celltype)) stop("Unexpected Treatment labels after filtering.")
if (any(table(rna$celltype) == 0)) stop("One of TN/Combined has no cells.")

gene_sets_collection <- getGmt(gmt_file)
p62_pathways <- geneIds(gene_sets_collection)
if (length(p62_pathways) != 6) {
  warning("Expected 6 p62 pathways, found ", length(p62_pathways))
}
names(p62_pathways) <- c(
  "Hallmark_ROS",
  "Biocarta_ARE_Nrf2",
  "WP_Nrf2",
  "Hallmark_TNFa_NFkB",
  "Hallmark_PI3K_AKT_mTOR",
  "Hallmark_mTORC1"
)[seq_along(p62_pathways)]

new_score_names <- paste0("P62_Pathways", seq_along(p62_pathways))

for (nm in c(new_score_names, names(p62_pathways))) {
  if (nm %in% colnames(rna@meta.data)) rna@meta.data[[nm]] <- NULL
}
rna <- AddModuleScore(
  object = rna,
  features = p62_pathways,
  name = "P62_Pathways",
  seed = 2013
)
colnames(rna@meta.data)[
  match(new_score_names, colnames(rna@meta.data))
] <- names(p62_pathways)

pathway_names <- c("WP_Nrf2", "Hallmark_TNFa_NFkB", "Hallmark_mTORC1")
missing_scores <- setdiff(pathway_names, colnames(rna@meta.data))
if (length(missing_scores) > 0) {
  stop("Missing p62 pathway scores: ", paste(missing_scores, collapse = ", "))
}
cell_level_df <- FetchData(rna, vars = c("celltype", pathway_names))
cell_level_long_df <- cell_level_df %>%
  pivot_longer(
    cols = all_of(pathway_names),
    names_to = "Pathway",
    values_to = "Activity"
  ) %>%
  mutate(
    celltype = factor(celltype, levels = c("TN", "Combined")),
    Pathway = factor(
      Pathway,
      levels = c("Hallmark_mTORC1", "WP_Nrf2", "Hallmark_TNFa_NFkB")
    )
  )

cohens_d <- function(x, y) {
  x <- x[is.finite(x)]
  y <- y[is.finite(y)]
  n_x <- length(x)
  n_y <- length(y)
  if (n_x < 2 || n_y < 2) return(NA_real_)
  pooled_sd <- sqrt(
    ((n_x - 1) * stats::var(x) + (n_y - 1) * stats::var(y)) /
      (n_x + n_y - 2)
  )
  if (!is.finite(pooled_sd) || pooled_sd == 0) return(NA_real_)
  (mean(y) - mean(x)) / pooled_sd
}

effect_stats <- cell_level_long_df %>%
  group_by(Pathway) %>%
  group_modify(~ {
    tn <- .x$Activity[.x$celltype == "TN"]
    combined <- .x$Activity[.x$celltype == "Combined"]
    tn <- tn[is.finite(tn)]
    combined <- combined[is.finite(combined)]
    wt <- suppressWarnings(
      wilcox.test(tn, combined, exact = FALSE)
    )
    all_values <- c(tn, combined)
    y_range <- diff(range(all_values))
    if (!is.finite(y_range) || y_range == 0) y_range <- 1
    d <- cohens_d(tn, combined)
    tibble(
      group1 = "TN",
      group2 = "Combined",
      n_TN = length(tn),
      n_Combined = length(combined),
      mean_TN = mean(tn),
      mean_Combined = mean(combined),
      wilcoxon_p = unname(wt$p.value),
      cohens_d_Combined_minus_TN = d,
      y.position = max(all_values) + 0.16 * y_range,
      label = paste0(
        "p = ", format.pval(wt$p.value, digits = 3, eps = 1e-300),
        "\nCohen's d = ", ifelse(is.finite(d), sprintf("%.2f", d), "NA")
      )
    )
  }) %>%
  ungroup()

write.csv(
  effect_stats,
  file.path(table_dir, "17.p62_cell_level_wilcoxon_cohens_d_TN_vs_Combined.csv"),
  row.names = FALSE,
  quote = FALSE
)

custom_colors <- c("TN" = "#EFBED3", "Combined" = "#CCE0F5")
plot_pathways <- c("WP_Nrf2", "Hallmark_TNFa_NFkB")
p_cell_level_custom <- ggplot(
  dplyr::filter(cell_level_long_df, Pathway %in% plot_pathways),
  aes(x = celltype, y = Activity, fill = celltype)
) +
  geom_violin(trim = FALSE, scale = "width") +
  geom_boxplot(
    width = 0.15, outlier.shape = NA, fill = "white", color = "black"
  ) +
  facet_wrap(~ Pathway, scales = "free_y", ncol = 2) +
  labs(
    title = "p62-related Pathway Activity (Cell-level)",
    x = "Treatment Group",
    y = "Pathway Score (AddModuleScore)"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.position = "none",
    strip.text = element_text(face = "bold", size = 12),
    plot.margin = margin(5.5, 5.5, 18, 5.5)
  ) +
  scale_fill_manual(values = custom_colors) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.22))) +
  ggpubr::stat_pvalue_manual(
    dplyr::filter(effect_stats, Pathway %in% plot_pathways),
    label = "label",
    xmin = "group1",
    xmax = "group2",
    y.position = "y.position",
    tip.length = 0.01,
    bracket.size = 0.45,
    size = 3,
    inherit.aes = FALSE
  )

cell_pdf <- file.path(
  figure_dir, "17.p62_pathways_cell_level_comparison_new.pdf"
)
pdf(cell_pdf, width = 7.5, height = 4.5, useDingbats = FALSE)
print(p_cell_level_custom)
dev.off()
