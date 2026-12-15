# Selected GO and Hallmark enrichment plots

library(readxl)
library(ggplot2)

pd = read_xlsx('./output/seclect to plot - 副本.xlsx')
dt = pd

dt$log10p <- -log10(dt$p.adjust) * ifelse(dt$goup == "Downregulated", -1, 1)

level_order <- dt$Description[order(dt$log10p)]
dt$Description <- factor(dt$Description, levels = rev(level_order))

p <- ggplot(dt, aes(x = log10p, y = Description)) +
  geom_segment(aes(xend = 0, yend = Description),
               color = "gray50", linewidth = 0.8) +
  geom_point(aes(fill = goup, size = FoldEnrichment),
             shape = 21, color = "black") +

  scale_x_continuous(labels = abs) +
  scale_fill_manual(values = c("#377EB8", "#E41A1C")) +
  scale_size_continuous(range = c(3, 8)) +
  labs(x = "-log10(adj.P.Val)", y = NULL,
       fill = "Regulation", size = "FoldEnrich") +
  theme_classic(base_size = 12) +
  theme(axis.text.y = element_text(face = "bold"),
        legend.position = "right")
ggsave('p2_n.pdf', p, width = 10, height = 7)
