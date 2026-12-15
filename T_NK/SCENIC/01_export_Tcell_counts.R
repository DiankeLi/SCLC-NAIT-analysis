# Export T-cell expression matrices

SCLC_ROOT <- normalizePath(Sys.getenv("SCLC_PROJECT_DIR", "."), mustWork = TRUE)

source_path_01 <- file.path(SCLC_ROOT, "data_out/all_lineage_qs/all_lineage_qs_notumor/cd4_without_treg.qs")
source_path_02 <- file.path(SCLC_ROOT, "data_out/tnk/cd4_scenic_v2")
source_path_03 <- file.path(SCLC_ROOT, "data_out/all_lineage_qs/all_lineage_qs_notumor/cd8t.qs")
source_path_04 <- file.path(SCLC_ROOT, "data_out/tnk/cd8_scenic_v2")

library(Seurat)
library(qs)
library(Matrix)
library(data.table)

core_genes_master <- unique(c(
  "TCF7", "LEF1", "MYB", "ID3", "BCL6", "MAF", "TOX", "PRDM1",
  "ETV1", "ETV7", "BATF", "TBX21", "EOMES", "ZNF683", "NR4A1", "NR4A2",
  "CXCL13", "IL21", "CD40LG", "CXCR5", "IL7R", "SELL", "SLAMF6",
  "GZMB", "PRF1", "IFNG", "GNLY",
  "HAVCR2", "ENTPD1", "LAG3", "TIGIT", "PDCD1", "CD101", "CD38", "CTLA4"
))

export_scenic_tcell <- function(seurat_obj, out_prefix, out_dir, core_genes, min_pct = 0.05, n_threads = 10) {

  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

  counts_mat <- GetAssayData(seurat_obj, assay = "RNA", slot = "counts")

  threshold <- ncol(seurat_obj) * min_pct
  expressed_cells <- rowSums(counts_mat > 0)
  genes_keep <- names(expressed_cells[expressed_cells > threshold])

  noise_genes <- grep(pattern = "^TR[ABGD][VJC]|^IG[HKL][VJC]|^RPS|^RPL|^MT-|^HB[AB]", x = genes_keep, value = TRUE)
  genes_keep_clean <- setdiff(genes_keep, noise_genes)

  final_genes <- unique(c(genes_keep_clean, intersect(core_genes, rownames(seurat_obj))))

  dense_mat <- t(as.matrix(counts_mat[final_genes, ]))

  df_out <- as.data.frame(dense_mat)
  df_out$CellID <- rownames(df_out)
  df_out <- df_out[, c("CellID", setdiff(colnames(df_out), "CellID"))]

  out_file <- file.path(out_dir, paste0(out_prefix, "_exp_fast.csv"))
  fwrite(df_out, file = out_file, nThread = n_threads)

  rm(counts_mat, dense_mat, df_out)
  gc()
}

rna4 <- qread(source_path_01, nthreads = 6)
export_scenic_tcell(seurat_obj = rna4,
                    out_prefix = "cd4",
                    out_dir = source_path_02,
                    core_genes = core_genes_master)
rm(rna4); gc()

rna8 <- qread(source_path_03, nthreads = 6)
export_scenic_tcell(seurat_obj = rna8,
                    out_prefix = "cd8",
                    out_dir = source_path_04,
                    core_genes = core_genes_master)
rm(rna8); gc()
