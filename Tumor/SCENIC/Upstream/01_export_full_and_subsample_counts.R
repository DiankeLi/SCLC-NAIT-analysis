# Full and subsampled tumor expression matrices

SCLC_ROOT <- normalizePath(Sys.getenv("SCLC_PROJECT_DIR", "."), mustWork = TRUE)

library(Seurat)
library(Matrix)
library(data.table)

base_out_dir <- file.path(SCLC_ROOT, "data_out/tumor_new")

export_scenic_matrix <- function(seurat_obj, out_prefix, out_dir, min_pct = 0.05, n_threads = 10) {

  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

  counts_mat <- GetAssayData(seurat_obj, assay = "RNA", slot = "counts")

  threshold <- ncol(seurat_obj) * min_pct
  expressed_cells <- rowSums(counts_mat > 0)
  genes_keep <- names(expressed_cells[expressed_cells > threshold])

  dense_mat <- t(as.matrix(counts_mat[genes_keep, ]))

  df_out <- as.data.frame(dense_mat)
  df_out$CellID <- rownames(df_out)
  df_out <- df_out[, c("CellID", setdiff(colnames(df_out), "CellID"))]

  out_file <- file.path(out_dir, paste0(out_prefix, "_exp_fast.csv"))
  fwrite(df_out, file = out_file, nThread = n_threads)

  rm(counts_mat, dense_mat, df_out)
  gc()
}

rna <- readRDS(file.path(SCLC_ROOT, "data_out/tumor_new/6_rnamSCLC_clustered.rds"))

rna <- subset(rna, Resp != 'PD-recurrence')

out_tumor <- file.path(base_out_dir, "scenic_tumor")
export_scenic_matrix(seurat_obj = rna, out_prefix = "tumor", out_dir = out_tumor)

rm(rna)
gc()

library(dplyr)
library(tibble)

rna <- readRDS(file.path(SCLC_ROOT, "data_out/tumor_new/6_rnamSCLC_clustered.rds"))
rna <- subset(rna, Resp != 'PD-recurrence')

max_cells_per_sample <- 1000

set.seed(2026)
sampled_meta <- rna@meta.data %>%
  rownames_to_column("CellID") %>%
  group_by(sample) %>%

  slice_sample(n = max_cells_per_sample, replace = FALSE)

sampled_cells <- sampled_meta$CellID
rna_sub <- subset(rna, cells = sampled_cells)

counts_mat <- GetAssayData(rna_sub, assay = "RNA", slot = "counts")

min_pct <- 0.05
threshold <- ncol(rna_sub) * min_pct
expressed_cells <- rowSums(counts_mat > 0)
genes_keep <- names(expressed_cells[expressed_cells > threshold])

dense_mat <- t(as.matrix(counts_mat[genes_keep, ]))
df_out <- as.data.frame(dense_mat)
df_out$CellID <- rownames(df_out)
df_out <- df_out[, c("CellID", setdiff(colnames(df_out), "CellID"))]

out_dir <- file.path(SCLC_ROOT, "data_out/tumor_new/scenic_tumor_sub")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

out_file <- file.path(out_dir, "tumor_sub_exp_fast.csv")
fwrite(df_out, file = out_file, nThread = 10)
