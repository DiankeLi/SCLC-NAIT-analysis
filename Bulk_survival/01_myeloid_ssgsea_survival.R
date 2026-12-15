# Marker signatures and survival analysis

library(data.table)
library(GSVA)
library(survival)
marker_dir <- "data/markers"
expression_file <- "data/exp_aligned.rds"
clinical_file <- "data/cli_aligned.rds"
output_dir <- "outputs/Bulk_survival"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
Sys.setlocale("LC_COLLATE", "C")

run_myeloid_analysis <- function(marker_dir, expression_file, clinical_file, output_dir) {
  csv_files = list.files(marker_dir, pattern = "\\.csv$", full.names = TRUE)
  csv_files = csv_files[!grepl("Legend", basename(csv_files))]
  stopifnot(length(csv_files) == 12)
  exp = readRDS(expression_file)
  cli = readRDS(clinical_file)
  stopifnot(identical(rownames(cli), colnames(exp)))
  stopifnot(all(cli[["ACTARM.2"]] %in% c("atezo", "placebo")))
  
  pairs = data.table(lineage = character(), cluster = character())
  for (f in csv_files) {
      lineage = gsub("\\.csv$", "", basename(f))
      d0 = fread(f)
      pairs = rbind(pairs, data.table(lineage = lineage, cluster = unique(d0[["cluster"]])))
  }
  dup_clusters = unique(pairs[["cluster"]][duplicated(pairs[["cluster"]])])
  gene_set_list = list()
  sum_rows = list()
  for (f in csv_files) {
      lineage = gsub("\\.csv$", "", basename(f))
      d = fread(f)
      req = c("p_val_adj", "avg_log2FC", "cluster", "gene")
      stopifnot(all(req %in% colnames(d)))
      d = d[p_val_adj < 0.05]
      if (nrow(d) == 0) 
          next
      for (cl in unique(d[["cluster"]])) {
          sub = d[cluster == cl]
          genes = unique(sub[order(-avg_log2FC), gene])
          genes = head(genes, 100)
          gs_name = if (cl %in% dup_clusters) 
              paste0(lineage, "::", cl)
          else cl
          genes_in_exp = intersect(genes, rownames(exp))
          n_dropped = length(setdiff(genes, rownames(exp)))
          if (length(genes_in_exp) > 0) {
              gene_set_list[[gs_name]] = genes_in_exp
          }
          sum_rows[[length(sum_rows) + 1]] = data.table(lineage = lineage, cluster = cl, gene_set = gs_name, 
              n_filtered = nrow(sub), n_top100 = length(genes), n_in_exp = length(genes_in_exp), n_dropped = n_dropped)
      }
  }
  gs_summary = rbindlist(sum_rows)
  n_gs = length(gene_set_list)
  saveRDS(gene_set_list, file.path(output_dir, "marker_gene_sets.rds"))
  fwrite(gs_summary, file.path(output_dir, "marker_gene_sets_summary.csv"))
  max_gs_n = max(lengths(gene_set_list))
  gene_mat = do.call(rbind, lapply(gene_set_list, function(g) c(g, rep("", max_gs_n - length(g)))))
  tab3 = data.table(gene_set = names(gene_set_list), source_link = rep(NA, length(gene_set_list)))
  tab3 = cbind(tab3, as.data.table(gene_mat, check.names = FALSE))
  tab3_file = file.path(output_dir, paste0("Table S3. Gene sets and signatures used for scoring and enrichment analysis.csv"))
  fwrite(tab3, tab3_file, col.names = FALSE, na = "NA", quote = FALSE)
  
  ssgsea.scores = gsva(as.matrix(exp), gene_set_list, method = "ssgsea", kcdf = "Gaussian", abs.ranking = TRUE, 
      verbose = FALSE)
  ssgsea.df = as.data.frame(t(ssgsea.scores), check.names = FALSE)
  stopifnot(identical(rownames(ssgsea.df), rownames(cli)))
  saveRDS(ssgsea.df, file.path(output_dir, "ssgsea_scores.rds"))
  ssgsea.csv = cbind(data.table(sample = rownames(ssgsea.df)), as.data.table(ssgsea.df))
  fwrite(ssgsea.csv, file.path(output_dir, "ssgsea_scores.csv"))
  
  surv_cols = c("ACTARM.2", "OS_MONTHS", "OS_CENSOR", "PFS_MONTHS", "PFS_CENSOR")
  data_all = cbind(ssgsea.df, cli[, surv_cols])
  med_rows = list()
  group_list = list()
  for (gs in colnames(ssgsea.df)) {
      score = data_all[[gs]]
      med = median(score)
      grp = ifelse(score >= med, "High", "Low")
      group_list[[gs]] = grp
      tab = table(data_all[["ACTARM.2"]], grp)
      med_rows[[length(med_rows) + 1]] = data.table(gene_set = gs, median_score = med, n_high = sum(grp == 
          "High"), n_low = sum(grp == "Low"), n_atezo_high = if ("atezo" %in% rownames(tab)) 
          tab["atezo", "High"]
      else 0, n_placebo_high = if ("placebo" %in% rownames(tab)) 
          tab["placebo", "High"]
      else 0, n_atezo_low = if ("atezo" %in% rownames(tab)) 
          tab["atezo", "Low"]
      else 0, n_placebo_low = if ("placebo" %in% rownames(tab)) 
          tab["placebo", "Low"]
      else 0)
  }
  med_summary = rbindlist(med_rows)
  fwrite(med_summary, file.path(output_dir, "median_split_summary.csv"))
  
  endpoints = data.table(endpoint = c("OS", "PFS"), time = c("OS_MONTHS", "PFS_MONTHS"), status = c("OS_CENSOR", 
      "PFS_CENSOR"))
  res_rows = list()
  int_p = list()
  for (gs in colnames(ssgsea.df)) {
      grp = group_list[[gs]]
      line_info = gs_summary[gene_set == gs]
      lineage = if (nrow(line_info) > 0) 
          line_info[["lineage"]][1]
      else NA
      cluster = if (nrow(line_info) > 0) 
          line_info[["cluster"]][1]
      else gs
      med_val = med_summary[gene_set == gs, median_score]
      for (ep in seq_len(nrow(endpoints))) {
          en = endpoints[ep]
          tcol = en[["time"]]
          scol = en[["status"]]
          p_int = NA
          fit0 = tryCatch(coxph(Surv(data_all[[tcol]], data_all[[scol]]) ~ factor(data_all[["ACTARM.2"]], 
              levels = c("placebo", "atezo")) + factor(grp, levels = c("Low", "High"))), error = function(e) NULL)
          fit1 = tryCatch(coxph(Surv(data_all[[tcol]], data_all[[scol]]) ~ factor(data_all[["ACTARM.2"]], 
              levels = c("placebo", "atezo")) * factor(grp, levels = c("Low", "High"))), error = function(e) NULL)
          if (!is.null(fit0) && !is.null(fit1)) {
              p_int = tryCatch(anova(fit0, fit1, test = "Chisq")[["Pr(>|Chi|)"]][2], error = function(e) NA)
          }
          int_p[[length(int_p) + 1]] = data.table(gene_set = gs, endpoint = en[["endpoint"]], interaction_p = p_int)
      }
      for (gr in c("High", "Low")) {
          sel = grp == gr
          for (ep in seq_len(nrow(endpoints))) {
              en = endpoints[ep]
              tcol = en[["time"]]
              scol = en[["status"]]
              sub = data_all[sel, ]
              sub = sub[!is.na(sub[[tcol]]) & !is.na(sub[[scol]]), ]
              n_all = nrow(sub)
              n_ev = sum(sub[[scol]] == 1)
              n_atezo = sum(sub[["ACTARM.2"]] == "atezo")
              n_place = sum(sub[["ACTARM.2"]] == "placebo")
              ev_atezo = sum(sub[[scol]] == 1 & sub[["ACTARM.2"]] == "atezo")
              ev_place = sum(sub[[scol]] == 1 & sub[["ACTARM.2"]] == "placebo")
              hr = lo = hi = p_w = p_sc = p_ll = p_lr = NA
              msg = NA
              if (n_atezo > 0 && n_place > 0 && ev_atezo > 0 && ev_place > 0) {
                  fit = tryCatch(coxph(Surv(sub[[tcol]], sub[[scol]]) ~ factor(sub[["ACTARM.2"]], levels = c("placebo", 
                    "atezo"))), error = function(e) NULL)
                  if (!is.null(fit)) {
                    s = summary(fit)
                    hr = unname(exp(coef(fit)))
                    ci = unname(exp(confint(fit)))
                    lo = ci[1]
                    hi = ci[2]
                    p_w = unname(s[["coefficients"]][1, "Pr(>|z|)"])
                    p_sc = unname(s[["sctest"]]["pvalue"])
                    p_ll = unname(s[["logtest"]]["pvalue"])
                    lr = tryCatch(survdiff(Surv(sub[[tcol]], sub[[scol]]) ~ factor(sub[["ACTARM.2"]], levels = c("placebo", 
                      "atezo"))), error = function(e) NULL)
                    if (!is.null(lr)) {
                      p_lr = tryCatch(1 - pchisq(lr[["chisq"]], df = length(lr[["n"]]) - 1), error = function(e) NA)
                    }
                  }
                  else {
                    msg = "coxph 拟合失败"
                  }
              }
              else {
                  msg = "事件数或组内样本不足"
              }
              res_rows[[length(res_rows) + 1]] = data.table(lineage = lineage, cluster = cluster, gene_set = gs, 
                  endpoint = en[["endpoint"]], expression_group = gr, n = n_all, n_events = n_ev, n_atezo = n_atezo, 
                  n_placebo = n_place, events_atezo = ev_atezo, events_placebo = ev_place, HR = hr, HR_lower95 = lo, 
                  HR_upper95 = hi, p_wald = p_w, p_score = p_sc, p_loglik = p_ll, p_logrank = p_lr, note = msg)
          }
      }
  }
  int_df = rbindlist(int_p)
  
  int_df[, `:=`(p_interaction_BH, p.adjust(interaction_p, method = "BH")), by = endpoint]
  res_df = rbindlist(res_rows)
  res_df = merge(res_df, int_df[, .(gene_set, endpoint, interaction_p, p_interaction_BH)], by = c("gene_set", 
      "endpoint"), all.x = TRUE)
  res_df = merge(res_df, med_summary[, .(gene_set, median_score)], by = "gene_set", all.x = TRUE)
  setcolorder(res_df, c("lineage", "cluster", "gene_set", "endpoint", "expression_group", "median_score", 
      "n", "n_events", "n_atezo", "n_placebo", "events_atezo", "events_placebo", "HR", "HR_lower95", "HR_upper95", 
      "p_wald", "p_score", "p_loglik", "p_logrank", "interaction_p", "p_interaction_BH", "note"))
  res_df = res_df[order(lineage, cluster, endpoint, expression_group)]
  fwrite(res_df, file.path(output_dir, "survival_HR_table.csv"))
  invisible(res_df)
}

results <- run_myeloid_analysis(marker_dir, expression_file, clinical_file, output_dir)
