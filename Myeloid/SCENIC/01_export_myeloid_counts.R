# Export myeloid expression matrices

SCLC_ROOT <- normalizePath(Sys.getenv("SCLC_PROJECT_DIR", "."), mustWork = TRUE)

source_path_01 <- file.path(SCLC_ROOT, "data_out/monomacro")
source_path_02 <- file.path(SCLC_ROOT, "data_out/all_lineage_qs/all_lineage_qs_notumor/mono.qs")
source_path_03 <- file.path(SCLC_ROOT, "data_out/all_lineage_qs/all_lineage_qs_notumor/dc.qs")
source_path_04 <- file.path(SCLC_ROOT, "data_out/monomacro/mac.rna.qs")

library(Seurat)
library(qs)
library(Matrix)
library(data.table)

base_out_dir <- source_path_01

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

rnamo <- qread(source_path_02, nthreads = 6)
out_mono <- file.path(base_out_dir, "scenic_mono")

export_scenic_matrix(seurat_obj = rnamo, out_prefix = "mono", out_dir = out_mono)

rm(rnamo)
gc()

rnadc <- qread(source_path_03, nthreads = 6)
out_dc <- file.path(base_out_dir, "scenic_dc")

export_scenic_matrix(seurat_obj = rnadc, out_prefix = "dc", out_dir = out_dc)

rm(rnadc)
gc()

rnama <- qread(source_path_04, nthreads = 6)
out_mac <- file.path(base_out_dir, "scenic_mac")

export_scenic_matrix(seurat_obj = rnama, out_prefix = "mac", out_dir = out_mac)

rm(rnama)
gc()
