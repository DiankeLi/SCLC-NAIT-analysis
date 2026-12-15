# Sample-level CEBPD–SQSTM1 correlation

SCLC_ROOT <- normalizePath(Sys.getenv("SCLC_PROJECT_DIR", "."), mustWork = TRUE)

source_path_01 <- file.path(SCLC_ROOT, "data_out/tumor_new/14.sclc_tumor.qs")

suppressPackageStartupMessages({
  library(qs)
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(readr)
})

set.seed(123)
input_qs <- source_path_01
output_root <- file.path(SCLC_ROOT, "analysis/figure7_nmf_new")
fig_dir <- file.path(output_root, 'figures')
table_dir <- file.path(output_root, 'tables')
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

RNA <- qread(input_qs, nthreads = 8)

RNA <- subset(RNA, sample != 'LSY210831' & Resp != 'PD-recurrence')
RNA$group <- as.character(RNA$ICB_type)
RNA$group[RNA$group == 'anti-PD-L1' & RNA$Resp == 'NCPR'] <- 'Post_ICT'
RNA$group[RNA$group == 'anti-PD1' & RNA$Resp == 'NCPR'] <- 'Post_ICT'
RNA$group[RNA$group == 'chemo'] <- 'Post_CT'

keep_cells <- !is.na(RNA$group) & RNA$group %in% c('TN', 'Post_ICT')
RNA_keep <- subset(RNA, cells = colnames(RNA)[keep_cells])

required_genes <- c('CEBPD', 'SQSTM1')
missing_genes <- setdiff(required_genes, rownames(RNA_keep))
if (length(missing_genes) > 0) stop('Missing genes in Seurat object: ', paste(missing_genes, collapse = ', '))

expr <- FetchData(RNA_keep, vars = c(required_genes, 'sample', 'group'))
expr <- expr %>% filter(!is.na(sample), !is.na(CEBPD), !is.na(SQSTM1))

sample_df <- expr %>%
  group_by(sample, group) %>%
  summarise(
    CEBPD = mean(CEBPD, na.rm = TRUE),
    SQSTM1 = mean(SQSTM1, na.rm = TRUE),
    n_cells = dplyr::n(),
    .groups = 'drop'
  ) %>%
  arrange(sample)

if (nrow(sample_df) < 3) stop('Fewer than 3 eligible samples after filtering.')

cor_test <- suppressWarnings(cor.test(sample_df$CEBPD, sample_df$SQSTM1, method = 'spearman', exact = FALSE))
rho <- unname(cor_test$estimate)
pval <- cor_test$p.value
n_samples <- nrow(sample_df)

p <- ggplot(sample_df, aes(x = CEBPD, y = SQSTM1)) +
  geom_point(color = '#7FA0D5', size = 3.1, alpha = 0.9) +
  geom_smooth(method = 'lm', formula = y ~ x, se = FALSE,
              color = '#E76F64', linewidth = 1.0) +
  labs(
    x = 'CEBPD',
    y = 'SQSTM1',
    title = sprintf('Spearman r = %.2f; P = %s (n = %d)', rho, format.pval(pval, digits = 3, eps = 1e-300), n_samples)
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.major = element_line(color = '#E5E5E5', linewidth = 0.45),
    panel.grid.minor = element_line(color = '#F0F0F0', linewidth = 0.35),
    panel.border = element_rect(color = '#4D4D4D', fill = NA, linewidth = 0.55),
    axis.title = element_text(face = 'bold.italic', size = 15),
    axis.text = element_text(color = '#404040', size = 11),
    plot.title = element_text(face = 'italic', hjust = 0.5, size = 13.5, margin = margin(b = 8)),
    plot.margin = margin(10, 10, 8, 10)
  )

fig_path <- file.path(fig_dir, 'Tumor_CEBPD_vs_SQSTM1_sample_TN_Post_ICT.pdf')
table_path <- file.path(table_dir, 'Tumor_CEBPD_vs_SQSTM1_sample_TN_Post_ICT.csv')
write_csv(sample_df, table_path)
ggsave(fig_path, p, width = 5.5, height = 4.5, units = 'in', device = cairo_pdf)
