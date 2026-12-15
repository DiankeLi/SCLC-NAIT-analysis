# Doublet detection with DoubletFinder

SCLC_ROOT <- normalizePath(Sys.getenv("SCLC_PROJECT_DIR", "."), mustWork = TRUE)

source_path_01 <- file.path(SCLC_ROOT, "")

library(DoubletFinder)
library(tidyverse)
library(Seurat)

setwd(source_path_01)

load("data_out/1_scRNAlist_dcontx.rdata")

for (i in 1:length(scRNAlist)) {

  scRNAlist[[i]] <- NormalizeData(object = scRNAlist[[i]])
  scRNAlist[[i]] <- FindVariableFeatures(object = scRNAlist[[i]])
  scRNAlist[[i]] <- ScaleData(object = scRNAlist[[i]])
  scRNAlist[[i]] <- RunPCA(object = scRNAlist[[i]], do.print = FALSE)

  pcSelect <- 20

  scRNAlist[[i]] <- RunUMAP(scRNAlist[[i]], dims = 1:pcSelect, verbose=TRUE)
  scRNAlist[[i]] <- FindNeighbors(scRNAlist[[i]], dims = 1:pcSelect) %>% FindClusters(resolution = 0.5)

  sweep.res.list <- paramSweep_v3(scRNAlist[[i]], PCs = 1:pcSelect, sct = F)
  sweep.stats <- summarizeSweep(sweep.res.list, GT = FALSE)
  bcmvn <- find.pK(sweep.stats)
  pK_bcmvn <- bcmvn$pK[which.max(bcmvn$BCmetric)] %>% as.character() %>% as.numeric()

  DoubletRate = 0.025

  homotypic.prop <- modelHomotypic(scRNAlist[[i]]$seurat_clusters)
  nExp_poi <- round(DoubletRate*ncol(scRNAlist[[i]]))
  nExp_poi.adj <- round(nExp_poi*(1-homotypic.prop))

  scRNAlist[[i]] <- doubletFinder_v3(scRNAlist[[i]], PCs = 1:pcSelect, pN = 0.25, pK = pK_bcmvn,
                                     nExp = nExp_poi.adj, reuse.pANN = F, sct = F)
}

scRNAlist_sub <- list()
for (i in names(scRNAlist)){
    DF.res.colname <- grep("DF.classifications", colnames(scRNAlist[[i]]@meta.data), value = T)
    scRNAlist[[i]]$DF.res <- scRNAlist[[i]][[DF.res.colname]]
    scRNAlist_sub[[i]] <- subset(scRNAlist[[i]], DF.res == "Singlet")
}

save(scRNAlist, file = "data_out/2_scRNAlist_with_doublets_label.rdata")
save(scRNAlist_sub, file = "data_out/2_scRNAlist_remove_doublets.rdata")
