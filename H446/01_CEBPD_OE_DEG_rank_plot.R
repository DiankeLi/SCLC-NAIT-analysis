# CEBPD-OE DEG rank plot

library(readxl)
library(dplyr)
library(ggfun)
library(ggplot2)
library(ggrepel)

Sys.setenv(LANGUAGE = "en")
options(stringsAsFactors = FALSE)
gene_diff <- as.data.frame(read_excel("gene_diff.xls"))
colnames(gene_diff) = gsub('_OE-vs-EV', '', colnames(gene_diff))

deg_result <- gene_diff %>%
  dplyr::mutate(rank = -1 * rank(log2fc, ties.method= "max"))

deg_result_top_5 <- deg_result %>%
  subset(gene_symbol %in% c("CEBPD",	"WNT7B",	"HLA-DRB1",	"SERPINE1",
                            "EGFR",	"HOXB9",	"IL6",	"GFAP",
                            "ANGPTL4",	"TGFBI",	"GDF15",'CD55',	"TNFRSF10A",	"TNFSF9", 'SQSTM1'))  %>%
  dplyr::arrange(desc(log2fc))

deg_result = deg_result[-c(1:5),]

pdf('deg.rankplot5nn.pdf', width = 6, height = 7)
deg_result %>% subset(log2fc > 0)  %>%
  ggplot() +
  geom_point(aes(x = rank, y = log2fc, color = deseq2_pvalue, size = abs(log2fc))) +
  scale_x_continuous(breaks = c( -4400, -3700,-3000, -2300),
                     labels = c(0, 700, 1400, 2100)) +
  scale_color_gradient2(low ='#ff0000',high ='#F0E442',mid = "#ffffff", midpoint = 0.02, name = "deseq2_pvalue") +
  geom_hline(yintercept = 0) +
  geom_vline(xintercept = -2200) +
  geom_text_repel(data = deg_result_top_5,max.overlaps = 30,
                  aes(x = rank + 50, y = log2fc, label = gene_symbol),
                  box.padding = 0.5, nudge_x = 200,
                  nudge_y = 0.2,segment.curvature = 0.1,
                  segment.ncp = 3,segment.angle = 20,
                  direction = "y", hjust = "left") +

  scale_size(range = c(1,7), name = "log2(Fold Change)") +
  labs(x = "Rank of differentially expressed genes",
       y = "log2fc") +
  theme_bw() +
  theme(
    legend.background = element_roundrect(color = "#808080",linetype = 1),
    axis.text = element_text(color = "#000000", size = 12.5),
    axis.title = element_text(color = "#000000", size = 15)
  )+ggtitle("DEG")

dev.off()
