#!/usr/bin/env Rscript
# Tumor hypoxia scoring


SCLC_ROOT <- normalizePath(Sys.getenv("SCLC_PROJECT_DIR", "."), mustWork = TRUE)

analysis_root <- file.path(SCLC_ROOT, "analysis/tumor_analysis_20261110_hypoxia")
tumor_file <- paste0(
  file.path(SCLC_ROOT, "data_out/tumor_new/"),
  "6_rnamSCLC_clustered.rds"
)
group_order <- c("TN", "Post_ICT")
score_file <- file.path(analysis_root, "tables", "hypoxia_cell_scores.csv.gz")

score_hypoxia <- function() {
  suppressPackageStartupMessages(library(Seurat))

  hallmark <- msigdbr::msigdbr(species = "Homo sapiens", category = "H")
  hypoxia <- hallmark[hallmark$gs_name == "HALLMARK_HYPOXIA", , drop = FALSE]
  genes <- unique(hypoxia$gene_symbol)
  if (length(genes) != 200L || anyNA(genes) || any(!nzchar(genes))) {
    stop("Expected 200 distinct human HALLMARK_HYPOXIA gene symbols.")
  }
  msigdbr_version <- as.character(utils::packageVersion("msigdbr"))
  msigdb_version <- if ("db_version" %in% names(hypoxia)) {
    paste(unique(hypoxia$db_version), collapse = ", ")
  } else {
    paste("Bundled with msigdbr", msigdbr_version)
  }
  cat("Human HALLMARK_HYPOXIA, MSigDB:", msigdb_version,
      "msigdbr:", msigdbr_version, "\n")

  cat("Reading Seurat RDS:", tumor_file, "\n")
  rna <- readRDS(tumor_file)
  stopifnot(inherits(rna, "Seurat"), "RNA" %in% names(rna@assays))
  metadata <- rna[[]]
  fields <- c("sample", "Treatment", "Resp")
  stopifnot(all(fields %in% colnames(metadata)))
  cat("Source cell count:", nrow(metadata), "\n")
  print(with(metadata, table(Treatment, Resp, useNA = "ifany")))

  response_ok <- !is.na(metadata$Resp) & metadata$Resp != "PD-recurrence"
  treatment <- as.character(metadata$Treatment)
  if (anyNA(treatment[response_ok]) ||
      length(setdiff(treatment[response_ok], c("TN", "Combined", "Chemo")))) {
    stop("Missing or unexpected Treatment values in eligible cells.")
  }
  keep <- response_ok & treatment %in% c("TN", "Combined")
  cohort <- data.frame(
    sample = as.character(metadata$sample[keep]),
    group = ifelse(treatment[keep] == "TN", "TN", "Post_ICT"),
    row.names = rownames(metadata)[keep]
  )
  if (anyNA(cohort$sample) || any(!nzchar(cohort$sample)) ||
      anyDuplicated(unique(cohort)$sample) || !setequal(cohort$group, group_order)) {
    stop("Check sample identifiers and TN/Post_ICT group mapping.")
  }
  cat("Cells excluded by response:", sum(!response_ok), "\n")
  cat("Eligible Chemo cells excluded:", sum(response_ok & treatment %in% "Chemo"), "\n")
  cat("Included cells by group:\n")
  print(table(cohort$group))
  cat("Included samples by group:\n")
  print(table(unique(cohort)$group))
  if ("ICB_type" %in% names(metadata)) {
    cat("Included cells by treatment and checkpoint type:\n")
    print(table(cohort$group, metadata$ICB_type[keep], useNA = "ifany"))
  }

  expression <- SeuratObject::GetAssayData(rna, assay = "RNA", slot = "data")
  stopifnot(nrow(expression) > 0L, all(rownames(cohort) %in% colnames(expression)))
  matched_genes <- genes[genes %in% rownames(expression)]
  cat("Signature gene coverage:", length(matched_genes), "/", length(genes), "\n")
  if (length(matched_genes) < 0.8 * length(genes)) {
    stop("Fewer than 80% of Hallmark hypoxia genes matched the RNA assay.")
  }
  expression <- expression[, rownames(cohort), drop = FALSE]
  rm(rna, metadata)
  invisible(gc())
  scoring_object <- SeuratObject::CreateSeuratObject(
    counts = SeuratObject::CreateAssayObject(data = expression),
    assay = "RNA",
    meta.data = cohort
  )
  rm(expression)
  stopifnot(identical(colnames(scoring_object), rownames(cohort)))
  cat("Running AddModuleScore on RNA/data: seed=2013, nbin=24, ctrl=100\n")
  scoring_object <- Seurat::AddModuleScore(
    object = scoring_object,
    features = list(HALLMARK_HYPOXIA = matched_genes),
    assay = "RNA",
    slot = "data",
    name = "HypoxiaScore",
    nbin = 24L,
    ctrl = 100L,
    seed = 2013L
  )
  scores <- data.frame(
    cell_id = colnames(scoring_object),
    sample = cohort$sample,
    group = cohort$group,
    hypoxia_score = scoring_object[[]][["HypoxiaScore1"]]
  )
  stopifnot(nrow(scores) == nrow(cohort), all(is.finite(scores$hypoxia_score)))
  rm(scoring_object)
  invisible(gc())

  gene_coverage <- data.frame(
    gene_set = "HALLMARK_HYPOXIA",
    msigdb_version = msigdb_version,
    msigdbr_version = msigdbr_version,
    gene_symbol = genes,
    included_in_score = genes %in% matched_genes
  )
  utils::write.csv(gene_coverage,
                   file.path(analysis_root, "tables", "hallmark_hypoxia_gene_coverage.csv"),
                   row.names = FALSE)
  score_export <- scores
  score_export$hypoxia_score <- sprintf("%.17g", scores$hypoxia_score)
  con <- gzfile(score_file, open = "wt")
  tryCatch(utils::write.csv(score_export, con, row.names = FALSE, quote = 1:3),
           finally = close(con))
  capture.output(sessionInfo(), file = file.path(analysis_root, "logs", "sessionInfo.txt"))
  scores
}

render_hypoxia <- function(scores) {
  suppressPackageStartupMessages(library(ggplot2))
  scores$group <- factor(scores$group, levels = group_order)
  stopifnot(!anyNA(scores$group), all(is.finite(scores$hypoxia_score)))
  tn <- scores$hypoxia_score[scores$group == "TN"]
  post_ict <- scores$hypoxia_score[scores$group == "Post_ICT"]
  n_tn <- length(tn)
  n_post_ict <- length(post_ict)
  stopifnot(n_tn >= 2L, n_post_ict >= 2L)
  mean_tn <- mean(tn)
  mean_post_ict <- mean(post_ict)
  median_tn <- stats::median(tn)
  sd_tn <- stats::sd(tn)
  sd_post_ict <- stats::sd(post_ict)
  pooled_sd <- sqrt(((n_tn - 1L) * sd_tn^2 + (n_post_ict - 1L) * sd_post_ict^2) /
                    (n_tn + n_post_ict - 2L))
  stopifnot(is.finite(pooled_sd), pooled_sd > 0)
  cohens_d <- (mean_post_ict - mean_tn) / pooled_sd

  wilcox <- stats::wilcox.test(tn, post_ict, alternative = "two.sided", exact = FALSE)
  p_label <- if (wilcox$p.value < .Machine$double.eps) {
    sprintf("p < %.2e", .Machine$double.eps)
  } else {
    paste("p =", format(wilcox$p.value, digits = 3L, trim = TRUE))
  }
  d_label <- sprintf("Cohen's d = %.2f", cohens_d)
  stats <- data.frame(
    comparison = "Post_ICT - TN",
    unit = "cell",
    n_cells_TN = n_tn,
    n_cells_Post_ICT = n_post_ict,
    n_samples_TN = length(unique(scores$sample[scores$group == "TN"])),
    n_samples_Post_ICT = length(unique(scores$sample[scores$group == "Post_ICT"])),
    mean_TN = mean_tn,
    mean_Post_ICT = mean_post_ict,
    sd_TN = sd_tn,
    sd_Post_ICT = sd_post_ict,
    pooled_sd = pooled_sd,
    cohens_d = cohens_d,
    wilcoxon_W_TN = unname(wilcox$statistic),
    wilcoxon_p = wilcox$p.value,
    p_display = p_label,
    median_TN = median_tn
  )

  score_range <- range(scores$hypoxia_score)
  score_span <- diff(score_range)
  reference_ticks <- c(0, 0.25, 0.50)
  ticks <- if (all(reference_ticks >= score_range[1L] & reference_ticks <= score_range[2L])) {
    reference_ticks
  } else {
    pretty(score_range, n = 4L)
  }
  ticks <- ticks[ticks >= score_range[1L] & ticks <= score_range[2L]]
  comparison_y <- score_range[2L] + 0.06 * score_span
  plot <- ggplot(scores, aes(x = group, y = hypoxia_score)) +
    geom_violin(aes(fill = group), width = 0.55, scale = "width", trim = TRUE,
                colour = "black", linewidth = 0.45) +
    geom_hline(yintercept = median_tn, colour = "black", linetype = "dashed",
               linewidth = 0.28) +
    geom_boxplot(width = 0.105, outlier.shape = NA, fill = "white",
                 colour = "black", linewidth = 0.42) +
    annotate("segment", x = 1, xend = 2, y = comparison_y, yend = comparison_y,
             linewidth = 0.52) +
    annotate("text", x = 1.5, y = comparison_y + 0.035 * score_span,
             label = paste(p_label, d_label, sep = "\n"), vjust = 0,
             size = 3.25, lineheight = 1.04, family = "Arial") +
    scale_fill_manual(values = c(TN = "#93C5EA", Post_ICT = "#A496C8")) +
    scale_x_discrete(expand = expansion(add = 0.62)) +
    scale_y_continuous(breaks = ticks, labels = function(x) sprintf("%.2f", x),
                       expand = expansion(mult = 0)) +
    coord_cartesian(ylim = c(score_range[1L] - 0.05 * score_span, comparison_y),
                    clip = "off") +
    labs(x = NULL, y = "Hypoxia score") +
    theme_classic(base_family = "Arial", base_size = 10) +
    theme(
      axis.line = element_line(colour = "black", linewidth = 0.63),
      axis.ticks = element_blank(),
      axis.text = element_text(colour = "black", size = 10),
      axis.text.x = element_text(margin = margin(t = 4)),
      axis.title.y = element_text(face = "bold", size = 11, margin = margin(r = 4)),
      legend.position = "none",
      plot.margin = margin(t = 49, r = 26, b = 40, l = 11)
    )

  figure_stem <- file.path(analysis_root, "figures", "Figure5E_Hypoxia_TN_vs_Post_ICT")
  draw_figure <- function(open_device) {
    open_device()
    on.exit(grDevices::dev.off())
    print(plot)
    grid::grid.text("E", x = 0.11, y = 0.95,
                    gp = grid::gpar(fontfamily = "Arial", fontface = "bold", fontsize = 13))
  }
  draw_figure(function() grDevices::cairo_pdf(
    paste0(figure_stem, ".pdf"), width = 3, height = 4.08, family = "Arial", bg = "white"
  ))
  draw_figure(function() svglite::svglite(
    paste0(figure_stem, ".svg"), width = 3, height = 4.08, bg = "white"
  ))
  draw_figure(function() ragg::agg_png(
    paste0(figure_stem, ".png"), width = 3, height = 4.08, units = "in",
    res = 600, background = "white"
  ))
  utils::write.csv(stats, file.path(analysis_root, "tables", "hypoxia_cell_level_statistics.csv"),
                   row.names = FALSE)
  print(stats, row.names = FALSE)
  cat("Figure saved:", paste0(figure_stem, ".pdf"), "\n")
  invisible(stats)
}

run_hypoxia <- function(render_only = FALSE) {
  stopifnot(dir.exists(analysis_root))
  for (directory in c("figures", "tables", "logs")) {
    dir.create(file.path(analysis_root, directory), showWarnings = FALSE)
  }
  if (render_only) {
    scores <- utils::read.csv(score_file, stringsAsFactors = FALSE)
  } else {
    scores <- score_hypoxia()
  }
  render_hypoxia(scores)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  stopifnot(length(args) == 0L || identical(args, "--render-only"))
  run_hypoxia(render_only = length(args) == 1L)
}
