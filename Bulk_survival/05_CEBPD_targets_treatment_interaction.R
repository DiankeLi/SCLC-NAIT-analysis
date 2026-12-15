# Candidate gene–treatment interactions

SCLC_ROOT <- normalizePath(Sys.getenv("SCLC_PROJECT_DIR", "."), mustWork = TRUE)

library(readxl)
library(dplyr)
library(survival)
library(forestplot)
library(grid)

setwd(file.path(SCLC_ROOT, "local_analysis/impow133_local"))

exp = read.csv('./impower133_bulk/go30081_anonymized_tpm.csv', row.names = 1)
rownames(exp) = as.character(exp[,1])
exp[,1] = NULL
cli = read.csv('./impower133_bulk/go30081_EGA_clinical_biomarkerdata_anonymized.csv', row.names = 1)
colnames(exp) = gsub('SAMPLE.', '', colnames(exp))
cli$trunc_anonymized_sample_ids = gsub('SAMPLE-', '', cli$trunc_anonymized_sample_ids)
rownames(cli)  = cli$trunc_anonymized_sample_ids
ss = intersect(rownames(cli), colnames(exp))
cli = cli[ss, ]
exp = exp[,ss]

gene_diff <- as.data.frame(read_excel("gene_diff.xls"))
colnames(gene_diff) = gsub('_OE-vs-EV', '', colnames(gene_diff))

clup = head(arrange(subset(gene_diff,  deseq2_qvalue < 0.05), desc(log2fc)),50)

gene <- clup$gene_symbol
gene = intersect(gene, rownames(exp))
feta = t(exp[gene,])

data=cbind(feta, cli[,c('ACTARM.2','PFS_MONTHS','PFS_CENSOR','OS_MONTHS','OS_CENSOR')])
data$group = data$'ACTARM.2'
data$Group2 = ifelse(data$group == "placebo","A","B")
start_gene_col <- which(colnames(data) == "GPAT3")
end_gene_col <- which(colnames(data) == "CAMK2N1")
modules <- colnames(data)[start_gene_col:end_gene_col]

cox_results <- list()
for (module in modules) {

  module_quoted <- paste0("`", module, "`")

  formula_str <- paste0("Surv(OS_MONTHS, OS_CENSOR) ~ Group2 + ", module_quoted, " + Group2 * ", module_quoted)

  formula <- as.formula(formula_str)

  cox_model <- coxph(formula, data = data)

  cox_results[[module]] <- cox_model
}

all_modules_res_df <- data.frame(Module = character(),
                                 HR = numeric(),
                                 P_Value = numeric(),
                                 Lower_95 = numeric(),
                                 Upper_95 = numeric(),
                                 stringsAsFactors = FALSE)

for(module in names(cox_results)) {

  summary_res <- summary(cox_results[[module]])

  interaction_term <- paste0("Group2B:", module)

  if(interaction_term %in% rownames(summary_res$coefficients)) {

    hr <- summary_res$coefficients[interaction_term, "exp(coef)"]
    p_value <- summary_res$coefficients[interaction_term, "Pr(>|z|)"]
    lower_95 <- summary_res$conf.int[interaction_term, "lower .95"]
    upper_95 <- summary_res$conf.int[interaction_term, "upper .95"]

    module_res_df <- data.frame(Module = module,
                                HR = hr,
                                P_Value = p_value,
                                Lower_95 = lower_95,
                                Upper_95 = upper_95,
                                stringsAsFactors = FALSE)

    all_modules_res_df <- rbind(all_modules_res_df, module_res_df)
  }
}

symb = head(arrange(all_modules_res_df, by = P_Value),8)$Module
pdff = subset(all_modules_res_df, Module %in% unique(symb))
pdff = arrange(pdff, by = P_Value)

pdff_processed <- pdff %>%

  mutate(
    p_pretty = if_else(P_Value < 0.001, "< 0.001", sprintf("%.3f", P_Value)),

    hr_ci_text = sprintf("%.2f (%.2f - %.2f)", HR, Lower_95, Upper_95),

    space = "   "
  ) %>%

  select(Module, hr_ci_text, p_pretty, space, HR, Lower_95, Upper_95)
table_text <- pdff_processed %>%
  select(Module, hr_ci_text, p_pretty, space) %>%
  as.matrix()

table_text <- rbind(
  c("Module", "HR (95% CI)", "P Value", ""),
  table_text
)

mean_vec <- c(NA, pdff_processed$HR)
lower_vec <- c(NA, pdff_processed$Lower_95)
upper_vec <- c(NA, pdff_processed$Upper_95)
forestplot(
  labeltext = table_text,
  mean = mean_vec,
  lower = lower_vec,
  upper = upper_vec,

  is.summary = c(TRUE, rep(FALSE, nrow(pdff))),
  xlog = TRUE,

  boxsize = 0.25,
  lineheight = "auto",
  col = fpColors(box = "royalblue",
                 line = "darkblue",
                 summary = "royalblue"),
  lwd.ci = 2,
  ci.vertices = TRUE,
  ci.vertices.height = 0.1,

  xlab = "Hazard Ratio (HR)",
  xticks = c(0.8, 1.0, 1.5, 2.0, 2.5),
  zero = 1,
  lwd.zero = 2,
  col.zero = "gray50",
  grid = TRUE,

  title = "Forest Plot of Gene Modules",
  graph.pos = 4,

  txt_gp = fpTxtGp(label = gpar(fontfamily = "Arial", cex = 1.0),
                   ticks = gpar(fontfamily = "Arial", cex = 0.85),
                   xlab = gpar(fontfamily = "Arial", cex = 1.2),
                   title = gpar(fontfamily = "Arial", cex = 1.4, fontface="bold")),
  align = c("l", "c", "c", "c"),

  colgap = unit(8, "mm"),
  mar = unit(c(5,0,5,0), "mm"),
  new_page = TRUE
)
