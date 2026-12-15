# Myeloid overall survival forest plot

library(data.table)
library(ggplot2)
result_dir <- "outputs/Bulk_survival"
output_file <- file.path(result_dir, "figure_4O_myeloid_OS.pdf")

plot_myeloid_forest = function(n_dir, part, clusters, out_file, n_label, ep = "OS") {
    tbl = fread(file.path(n_dir, "survival_HR_table.csv"))
    pd = tbl[endpoint == ep & cluster %in% clusters]
    if (nrow(pd) == 0) {
        return(invisible(NULL))
    }
    present = intersect(clusters, unique(pd[["cluster"]]))
    missing = setdiff(clusters, present)
    pd = pd[cluster %in% present]
    pd[, `:=`(p_label, sprintf("p=%.3f", p_wald))]
    pd[, `:=`(expression_group, factor(expression_group, levels = c("High", "Low")))]
    pd[, `:=`(cluster, factor(cluster, levels = rev(present)))]
    x_lo = min(0.4, min(pd[["HR_lower95"]], na.rm = TRUE), na.rm = TRUE)
    x_hi = max(1.2, max(pd[["HR_upper95"]], na.rm = TRUE), na.rm = TRUE)
    x_lo = floor(x_lo * 10)/10 - 0.1
    x_hi = ceiling(x_hi * 10)/10 + 0.1
    brks = seq(0.4, x_hi, by = 0.4)
    gg = ggplot(pd, aes(y = cluster, x = HR, color = expression_group)) + geom_vline(xintercept = 1, 
        linetype = "longdash", linewidth = 1, color = "black") + geom_errorbar(aes(xmin = HR_lower95, 
        xmax = HR_upper95), width = 0.3, position = position_dodge(width = 0.6), linewidth = 0.6) + geom_point(position = position_dodge(width = 0.6), 
        size = 4) + geom_text(aes(label = p_label, vjust = ifelse(expression_group == "High", 1.8, -1)), 
        position = position_dodge(width = 0.6), size = 3.5, show.legend = FALSE) + scale_color_manual(values = c(High = "#D95F5E", 
        Low = "#4A93B8")) + scale_x_continuous(breaks = brks, limits = c(x_lo, x_hi)) + labs(title = "IMpower133: myeloid scores", 
        subtitle = "Overall survival: atezolizumab vs placebo", x = "Hazard Ratio (95% CI)", y = NULL, 
        color = "Score stratum") + theme_classic() + theme(legend.position = "top", legend.justification = "center", 
        legend.title = element_text(face = "bold"), plot.title = element_text(face = "bold", hjust = 0.5, 
            size = 14), plot.subtitle = element_text(hjust = 0.5, size = 11), axis.text.y = element_text(face = "bold", 
            color = "black", size = 11), axis.text.x = element_text(color = "black", size = 10), panel.border = element_rect(color = "black", 
            fill = NA, linewidth = 1.2), axis.line = element_blank(), plot.title.position = "plot")
    n_cl = length(present)
    ggsave(out_file, gg, width = 5.5, height = max(4, 1.8 + 0.55 * n_cl), units = "in", limitsize = FALSE)
}

plot_myeloid_forest(result_dir, "myeloid",
  c("Mac-C5_CXCL10", "Mac-C6_SIGLEC10", "Mono-C4_CXCL10", "cDC2-C5_IDO1"),
  output_file, "Top-100 marker signatures", ep = "OS")
