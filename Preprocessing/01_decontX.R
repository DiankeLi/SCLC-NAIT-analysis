# Ambient RNA removal with decontX

library(Seurat)
library(tidyverse)
library(celda)
library(SingleCellExperiment)

SCLC_ROOT <- normalizePath(Sys.getenv("SCLC_PROJECT_DIR", "."), mustWork = TRUE)
input_dir <- file.path(SCLC_ROOT, "data", "10x")
output_file <- file.path(SCLC_ROOT, "data_out", "1_scRNAlist_dcontx.rdata")

files <- list.files(input_dir, pattern = "matrix")
samples.id <- sapply(strsplit(files, "_"), "[", 1)
filepath <- file.path(input_dir, files)

scRNAlist <- list()
for (i in seq_along(filepath)) {
  sc <- Read10X(filepath[i])
  scRNAlist[[samples.id[i]]] <- CreateSeuratObject(sc)
}

for (i in seq_along(scRNAlist)) {
  decontx.res <- decontX(x = scRNAlist[[i]]@assays[["RNA"]]@counts)
  scRNAlist[[i]]@assays[["RNA"]]@counts <- decontx.res[["decontXcounts"]]
}

dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
save(scRNAlist, file = output_file)
