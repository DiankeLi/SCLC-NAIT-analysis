# PCI-stratified survival in the atezolizumab arm

SCLC_ROOT <- normalizePath(Sys.getenv("SCLC_PROJECT_DIR", "."), mustWork = TRUE)

source_path_01 <- file.path(SCLC_ROOT, "local_analysis/rnaseq_sclc/PCI_Survival_Atezo_OptCut")
source_path_02 <- file.path(SCLC_ROOT, "local_analysis/cluster_survival/impower133_bulk/cli_aligned.rds")

library(tidyverse)
library(GSVA)
library(survival)
library(survminer)

out_dir <- source_path_01
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

exp_imp133 <- readRDS('./dtmp/imp133.rds')
cli_imp133 <- readRDS(source_path_02)

common_imp <- intersect(colnames(exp_imp133), rownames(cli_imp133))
exp_mat <- as.matrix(exp_imp133[, common_imp, drop = FALSE])
storage.mode(exp_mat) <- "numeric"

cli_df <- data.frame(
  Sample = common_imp,
  OS_time = as.numeric(cli_imp133[common_imp, "OS_MONTHS"]),
  OS_status = as.numeric(cli_imp133[common_imp, "OS_CENSOR"]),
  Arm = as.character(cli_imp133[common_imp, "ACTARM.2"]),
  stringsAsFactors = FALSE
)
rownames(cli_df) <- common_imp

scale_to_positive <- function(x) {
  x_min <- min(x, na.rm = TRUE)
  x_max <- max(x, na.rm = TRUE)
  if(is.na(x_min) || is.na(x_max)) return(rep(NA, length(x)))
  if(x_max == x_min) return(rep(1, length(x)))
  return( ((x - x_min) / (x_max - x_min)) + 0.1 )
}

if (!"CXCL13" %in% rownames(exp_mat)) stop("CXCL13 is absent from the expression matrix.")
cxcl13_expr <- as.numeric(exp_mat["CXCL13", ])

ahr_sig <- list(AhR_proxy = c('AHR', 'CYP1A1', 'CYP1B1', 'TIPARP', 'AHRR', 'IDO1', 'IL4I1'))
ahr_ssgsea <- gsva(exp_mat, ahr_sig, method = "ssgsea", verbose = FALSE)
ahr_score <- as.numeric(ahr_ssgsea[1, ])

cli_df$PCI <- scale_to_positive(ahr_score) / scale_to_positive(cxcl13_expr)

dat <- cli_df %>% filter(Arm == "atezo" & !is.na(OS_time) & !is.na(OS_status) & !is.na(PCI) & is.finite(PCI) & OS_time > 0)

if(nrow(dat) < 20) stop("Fewer than 20 evaluable samples.")

sc <- surv_cutpoint(dat, time = "OS_time", event = "OS_status", variables = "PCI", minprop = 0.15)
opt_cut <- sc$cutpoint$cutpoint[1]

dat$PCI_Group <- ifelse(dat$PCI > opt_cut, "PCI-high", "PCI-low")
dat$PCI_Group <- factor(dat$PCI_Group, levels = c("PCI-high", "PCI-low"))

fit <- survfit(Surv(OS_time, OS_status) ~ PCI_Group, data = dat)
p_val <- surv_pvalue(fit, data = dat)$pval

p_label <- paste0("p = ", signif(p_val, 3))

pci_colors_fixed <- c("#D06A33", "#4C9163")

p <- ggsurvplot(
  fit,
  data = dat,
  palette = pci_colors_fixed,
  pval = p_label,
  pval.coord = c(0, 0.05), pval.size = 5.5,
  conf.int = FALSE,
  risk.table = TRUE,
  risk.table.col = "strata",
  risk.table.y.text = FALSE,
  legend.title = "",
  legend.labs = c(
    sprintf("PCI-high (n = %d)", sum(dat$PCI_Group == "PCI-high")),
    sprintf("PCI-low (n = %d)", sum(dat$PCI_Group == "PCI-low"))
  ),
  title = "Prognostic Impact of CXCL13-AhR Pathological Coupling",
  subtitle = "PCI = AhR_proxy / CXCL13  |  Cohort: IMpower133 Atezo",
  xlab = "Time (Months)", ylab = "Survival probability",
  ggtheme = theme_classic() + theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 15, color = "black"),
    plot.subtitle = element_text(hjust = 0.5, face = "bold", size = 11, margin=margin(b=15)),
    axis.title = element_text(face = "bold", size = 13, color = "black"),
    axis.text = element_text(size = 11, color = "black"),
    legend.position = c(0.8, 0.85), legend.text = element_text(size = 11),
    legend.background = element_rect(fill = "transparent", color = NA),
    axis.line = element_line(linewidth = 0.8, color = "black"),
    axis.ticks = element_line(linewidth = 0.8, color = "black")
  ),
  tables.theme = theme_cleantable() + theme(
    plot.title = element_text(size = 12, face = "bold"),
    axis.title.x = element_blank(),
    axis.text.x = element_text(size = 11, color = "black"),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank()
  )
)

out_pdf <- file.path(out_dir, "KM_PCI_Survival_IMpower133_Atezo_OptCut_ExactP.pdf")
pdf(out_pdf, width = 5, height = 5.5, onefile = FALSE)
print(p)
dev.off()
