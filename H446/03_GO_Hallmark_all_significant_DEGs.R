# GO and Hallmark enrichment of H446 DEGs

parse_ratio <- function(x) {
  vapply(strsplit(as.character(x), "/", fixed = TRUE),
         function(z) as.numeric(z[1]) / as.numeric(z[2]), numeric(1))
}
dir.create("output_check", showWarnings = FALSE, recursive = TRUE)

library(readxl)
library(tidyverse)

gene_diff <- as.data.frame(read_excel("gene_diff.xls"))
colnames(gene_diff) = gsub('_OE-vs-EV', '', colnames(gene_diff))

rownames(gene_diff) = gene_diff$gene_symbol

Sys.setenv(LANGUAGE = "en")
options(stringsAsFactors = FALSE)

library(dplyr)
library(org.Hs.eg.db)
library(clusterProfiler)
library(DOSE)
library(ggplot2)
library(RColorBrewer)
library(enrichplot)
library(msigdbr)

des = subset(gene_diff, log2fc  > 0.25 & deseq2_qvalue   < 0.05)

selected_genes = rownames(des)

selected_entrez <- bitr(selected_genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = 'org.Hs.eg.db')

go_enrich <- enrichGO(gene = selected_entrez$ENTREZID, OrgDb = org.Hs.eg.db, ont = "ALL", pvalueCutoff = 0.05)

go_result <- as.data.frame(go_enrich)

go_enrich <- setReadable(go_enrich,
                         OrgDb = org.Hs.eg.db,
                         keyType = "ENTREZID")

go_enrich2 <- go_enrich@result %>%
  mutate(RichFactor = Count / as.numeric(sub("/\\d+", "", BgRatio)))

go_enrich2 <- go_enrich2 %>%
  mutate(FoldEnrichment = parse_ratio(GeneRatio) / parse_ratio(BgRatio))

grr = as.data.frame(go_enrich2)

write.csv(grr, "./output_check/GO_enrichment_results_grr.csv", row.names = T)

write.csv(go_result, "./output_check/GO_enrichment_results.csv", row.names = T)

hallmark_geneset <- msigdbr(species = "Homo sapiens", category = "H")

gene_list <- selected_entrez$ENTREZID

hallmark_enrich <- enricher(gene = gene_list, TERM2GENE = hallmark_geneset[, c("gs_name", "entrez_gene")])

hallmark_enrich <- setReadable(hallmark_enrich,
                         OrgDb = org.Hs.eg.db,
                         keyType = "ENTREZID")

hallmark_result <- as.data.frame(hallmark_enrich)

hallmark_enrich2 <- hallmark_enrich@result %>%
  mutate(RichFactor = Count / as.numeric(sub("/\\d+", "", BgRatio)))

hallmark_enrich2 <- hallmark_enrich2 %>%
  mutate(FoldEnrichment = parse_ratio(GeneRatio) / parse_ratio(BgRatio))

grrh = as.data.frame(hallmark_enrich2)

write.csv(grrh, "./output_check/hallmark_enrichment_results_grr.csv", row.names = T)
write.csv(hallmark_enrich@result, "./output_check/hallmark_enrichment_results.csv", row.names = T)

des = subset(gene_diff, log2fc  < -0.25 & deseq2_qvalue   < 0.05)

selected_genes = rownames(des)

selected_entrez <- bitr(selected_genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = 'org.Hs.eg.db')

go_enrich <- enrichGO(gene = selected_entrez$ENTREZID, OrgDb = org.Hs.eg.db, ont = "ALL", pvalueCutoff = 0.05)

go_result <- as.data.frame(go_enrich)

go_enrich <- setReadable(go_enrich,
                         OrgDb = org.Hs.eg.db,
                         keyType = "ENTREZID")

go_enrich2 <- go_enrich@result %>%
  mutate(RichFactor = Count / as.numeric(sub("/\\d+", "", BgRatio)))

go_enrich2 <- go_enrich2 %>%
  mutate(FoldEnrichment = parse_ratio(GeneRatio) / parse_ratio(BgRatio))

grr = as.data.frame(go_enrich2)

write.csv(grr, "./output_check/GO_enrichment_results_grr_down.csv", row.names = T)

write.csv(go_result, "./output_check/GO_enrichment_results_down.csv", row.names = T)

hallmark_geneset <- msigdbr(species = "Homo sapiens", category = "H")

gene_list <- selected_entrez$ENTREZID

hallmark_enrich <- enricher(gene = gene_list, TERM2GENE = hallmark_geneset[, c("gs_name", "entrez_gene")])

hallmark_enrich <- setReadable(hallmark_enrich,
                               OrgDb = org.Hs.eg.db,
                               keyType = "ENTREZID")

hallmark_result <- as.data.frame(hallmark_enrich)

hallmark_enrich2 <- hallmark_enrich@result %>%
  mutate(RichFactor = Count / as.numeric(sub("/\\d+", "", BgRatio)))

hallmark_enrich2 <- hallmark_enrich2 %>%
  mutate(FoldEnrichment = parse_ratio(GeneRatio) / parse_ratio(BgRatio))

grrh = as.data.frame(hallmark_enrich2)

write.csv(grrh, "./output_check/hallmark_enrichment_results_grr_down.csv", row.names = T)
write.csv(hallmark_enrich@result, "./output_check/hallmark_enrichment_results_down.csv", row.names = T)
