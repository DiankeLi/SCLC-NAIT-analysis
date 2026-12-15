# TN/Post_ICT regulon summaries

SCLC_ROOT <- normalizePath(Sys.getenv("SCLC_PROJECT_DIR", "."), mustWork = TRUE)

source_path_01 <- file.path(SCLC_ROOT, "")

options(stringsAsFactors = FALSE)
library(Seurat)
library(SCopeLoomR)
library(AUCell)
library(dplyr)
library(Matrix)

analysis_root <- file.path(SCLC_ROOT, "analysis/tumor_analysis_20260923")
project_root <- source_path_01
rds_file <- file.path(project_root, "data_out/tumor_new/6_rnamSCLC_clustered.rds")
loom_file <- file.path(project_root, "data_out/tumor_new/scenic_tumor/tumor_full_SCENIC.loom")
table_dir <- file.path(analysis_root, "tables")
group_levels <- c("TN", "Post_ICT")
top_n <- 8L
run_suffix <- "top8"

rna <- readRDS(rds_file)
stopifnot(inherits(rna, "Seurat"))
meta_all <- rna@meta.data
stopifnot(all(c("sample", "Treatment", "Resp") %in% colnames(meta_all)))

keep_resp <- !is.na(meta_all$Resp) & as.character(meta_all$Resp) != "PD-recurrence"
meta_resp <- meta_all[keep_resp, , drop = FALSE]
meta_resp$Treatment <- as.character(meta_resp$Treatment)
known_treatment <- c("TN", "Chemo", "Combined")
unknown_treatment <- setdiff(unique(meta_resp$Treatment), known_treatment)
if (length(unknown_treatment) || anyNA(meta_resp$Treatment)) stop("Unexpected/missing Treatment values: ", paste(c(unknown_treatment, if (anyNA(meta_resp$Treatment)) "NA"), collapse = ", "))
meta_resp$Group <- dplyr::recode(meta_resp$Treatment, Combined = "Post_ICT")
meta_analysis <- meta_resp[meta_resp$Group %in% group_levels, , drop = FALSE]
meta_analysis$Group <- factor(meta_analysis$Group, levels = group_levels)
stopifnot(identical(levels(droplevels(meta_analysis$Group)), group_levels), !anyNA(meta_analysis$sample))
sample_map <- data.frame(CellID = rownames(meta_analysis), sample = as.character(meta_analysis$sample), Group = as.character(meta_analysis$Group))
sample_info <- unique(sample_map[, c("sample", "Group"), drop = FALSE])
if (anyDuplicated(sample_info$sample)) stop("A sample maps to more than one analysis group.")
sample_info$Group <- factor(sample_info$Group, levels = group_levels)
sample_info <- sample_info %>% arrange(Group, sample)
rownames(sample_info) <- sample_info$sample

loom <- SCopeLoomR::open_loom(loom_file)
auc_object <- tryCatch(SCopeLoomR::get_regulons_AUC(loom, column.attr.name = "RegulonsAUC"), finally = SCopeLoomR::close_loom(loom))
auc_all <- as.matrix(AUCell::getAUC(auc_object)); rm(auc_object)
if (anyDuplicated(colnames(auc_all)) || anyDuplicated(rownames(auc_all))) stop("Duplicated cell or regulon IDs in AUCell matrix.")
missing_in_loom <- setdiff(rownames(meta_resp), colnames(auc_all))
extra_in_loom <- setdiff(colnames(auc_all), rownames(meta_resp))
if (length(missing_in_loom) || length(extra_in_loom)) stop("Filtered Seurat and full AUCell loom cell IDs do not match exactly.")
positive_rows <- grep("\\(\\+\\)$", rownames(auc_all), value = TRUE)
if (!length(positive_rows)) stop("No positive regulons found in RegulonsAUC.")
auc_positive <- auc_all[positive_rows, , drop = FALSE]; rm(auc_all)

cell_ids <- rownames(meta_analysis)
auc_analysis <- auc_positive[, cell_ids, drop = FALSE]
annotation <- setNames(factor(meta_analysis$Group, levels = group_levels), cell_ids)
stopifnot(identical(colnames(auc_analysis), names(annotation)))
rss <- SCENIC::calcRSS(AUC = auc_analysis, cellAnnotation = annotation)
rss <- as.matrix(rss)
if (!all(group_levels %in% colnames(rss))) stop("RSS output is missing a retained group.")
rss_df <- data.frame(Regulon = rownames(rss), rss, check.names = FALSE)
write.csv(rss_df, file.path(table_dir, paste0("RSS_scores_TN_vs_Post_ICT_", run_suffix, ".csv")), row.names = FALSE)
rss_top <- lapply(group_levels, function(g) rownames(rss)[head(order(rss[, g], decreasing = TRUE, na.last = NA), top_n)])
names(rss_top) <- group_levels
if (any(lengths(rss_top) != top_n)) stop("A group has fewer than the requested number of ranked regulons.")
rss_top_df <- bind_rows(lapply(group_levels, function(g) data.frame(Group = g, Rank = seq_along(rss_top[[g]]), Regulon = rss_top[[g]], TF = sub("\\(\\+\\)$", "", rss_top[[g]]), RSS = unname(rss[rss_top[[g]], g]))))
heatmap_regulons <- unique(unlist(rss_top, use.names = FALSE))
heatmap_tf_genes <- sub("\\(\\+\\)$", "", heatmap_regulons)
if (!("CEBPD(+)" %in% heatmap_regulons)) stop("CEBPD(+) is not among the selected per-group top eight regulons.")
write.csv(rss_top_df, file.path(table_dir, paste0("RSS_top_regulons_per_group_", run_suffix, ".csv")), row.names = FALSE)

sample_order <- sample_info$sample
cells_by_sample <- split(sample_map$CellID, sample_map$sample)
auc_sample <- vapply(sample_order, function(smp) rowMeans(auc_positive[heatmap_regulons, cells_by_sample[[smp]], drop = FALSE]), numeric(length(heatmap_regulons)))
auc_sample <- as.matrix(auc_sample); rownames(auc_sample) <- heatmap_regulons; colnames(auc_sample) <- sample_order
cebpd_auc_sample <- vapply(sample_order, function(smp) mean(auc_positive["CEBPD(+)" , cells_by_sample[[smp]]]), numeric(1))
names(cebpd_auc_sample) <- sample_order
expr_mat <- Seurat::GetAssayData(rna, assay = "RNA", slot = "data")
expression_genes <- unique(c("CEBPD", heatmap_tf_genes))
missing_tf_genes <- setdiff(expression_genes, rownames(expr_mat))
if (length(missing_tf_genes)) stop("Normalized RNA assay is missing TF genes: ", paste(missing_tf_genes, collapse = ", "))
if (length(setdiff(sample_map$CellID, colnames(expr_mat)))) stop("Some retained cells are missing from normalized RNA assay.")
expr_sample <- vapply(sample_order, function(smp) as.numeric(Matrix::rowMeans(expr_mat[expression_genes, cells_by_sample[[smp]], drop = FALSE])), numeric(length(expression_genes)))
expr_sample <- as.matrix(expr_sample); rownames(expr_sample) <- expression_genes; colnames(expr_sample) <- sample_order
write.csv(data.frame(Regulon = rownames(auc_sample), auc_sample, check.names = FALSE), file.path(table_dir, paste0("RSS_top_regulon_sample_mean_AUCell_TN_Post_ICT_", run_suffix, ".csv")), row.names = FALSE)
write.csv(data.frame(TF = heatmap_tf_genes, expr_sample[heatmap_tf_genes, , drop = FALSE], check.names = FALSE), file.path(table_dir, paste0("RSS_top_TF_sample_mean_expression_TN_Post_ICT_", run_suffix, ".csv")), row.names = FALSE)
write.csv(data.frame(Sample = sample_order, CEBPD_positive_regulon_AUCell = as.numeric(cebpd_auc_sample[sample_order])), file.path(table_dir, paste0("CEBPD_regulon_sample_mean_AUCell_TN_Post_ICT_", run_suffix, ".csv")), row.names = FALSE)
write.csv(sample_info, file.path(table_dir, paste0("sample_metadata_TN_Post_ICT_", run_suffix, ".csv")), row.names = FALSE)
cell_counts <- data.frame(Group = group_levels,
  n_cells = as.integer(table(factor(meta_analysis$Group, levels = group_levels))),
  n_samples = as.integer(table(factor(sample_info$Group, levels = group_levels))))
write.csv(cell_counts, file.path(table_dir, paste0("analysis_group_counts_TN_Post_ICT_", run_suffix, ".csv")), row.names = FALSE)

wilcox_summary <- function(values, groups) {
  x <- values[groups == "TN"]; y <- values[groups == "Post_ICT"]
  test <- stats::wilcox.test(x, y, exact = FALSE)
  c(n_TN = length(x), n_Post_ICT = length(y), mean_TN = mean(x, na.rm = TRUE), mean_Post_ICT = mean(y, na.rm = TRUE),
    median_TN = median(x, na.rm = TRUE), median_Post_ICT = median(y, na.rm = TRUE), p_value = test$p.value)
}
group_by_sample <- factor(as.character(sample_info$Group), levels = group_levels)
stats_expr <- bind_rows(lapply(heatmap_tf_genes, function(tf) {
  s <- wilcox_summary(as.numeric(expr_sample[tf, sample_info$sample]), group_by_sample)
  data.frame(TF = tf, as.list(s), check.names = FALSE)
}))
stats_expr$FDR_BH <- p.adjust(stats_expr$p_value, method = "BH")
write.csv(stats_expr, file.path(table_dir, paste0("RSS_top_TF_expression_sample_level_statistics_", run_suffix, ".csv")), row.names = FALSE)
cebpd_auc_stats <- wilcox_summary(as.numeric(cebpd_auc_sample[sample_info$sample]), group_by_sample)
cebpd_expr_stats <- wilcox_summary(as.numeric(expr_sample["CEBPD", sample_info$sample]), group_by_sample)
cebpd_stats <- data.frame(Metric = c("CEBPD normalized expression", "CEBPD(+) AUCell activity"), rbind(cebpd_expr_stats, cebpd_auc_stats), check.names = FALSE)
write.csv(cebpd_stats, file.path(table_dir, paste0("CEBPD_expression_and_regulon_activity_statistics_", run_suffix, ".csv")), row.names = FALSE)
