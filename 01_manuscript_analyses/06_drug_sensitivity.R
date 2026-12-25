
if (!exists("PROJECT_ROOT")) {
  if (!file.exists("config.R")) stop("Run scripts from the repository root.")
  source("config.R")
}
source(file.path(CODE_ROOT, "00_common.R"))
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggpubr) })

drug_data <- fread(PATHS$drug)
colnames(drug_data)[1] <- "sample"
risk <- fread(PATHS$risk_score)
risk$group <- ifelse(risk$group == "high", "High", "Low")

dat <- dplyr::inner_join(risk[, c("ID", "RS", "group")], drug_data,
                         by = c("ID" = "sample"))
drug_names <- setdiff(names(drug_data), "sample")

# ---- 1. group comparison for all compounds ------------------------------------
high <- dat[dat$group == "High", ]
low <- dat[dat$group == "Low", ]
drug_res <- rbindlist(lapply(drug_names, function(d) {
  tt <- t.test(low[[d]], high[[d]])
  data.table(drug = d, mean_high = mean(high[[d]], na.rm = TRUE),
             mean_low = mean(low[[d]], na.rm = TRUE), pvalue = tt$p.value)
}))
drug_res[, q := p.adjust(pvalue, "BH")]
setorder(drug_res, pvalue)
fwrite(drug_res, file.path(MAIN_TAB, "drug_sensitivity_t_test.csv"))

# ---- 2. boxplots and correlation for selected compounds (Figure 5d) -----------
use_drug <- c("Palbociclib_1054", "Trametinib_1372", "Selumetinib_1736",
              "Doramapimod_1042", "AZD6482_2169", "NU7441_1038")
use_drug <- intersect(use_drug, drug_names)

if (length(use_drug) > 0) {
  long <- dat %>%
    dplyr::select(ID, RS, group, dplyr::all_of(use_drug)) %>%
    tidyr::pivot_longer(cols = dplyr::all_of(use_drug),
                        names_to = "Drug", values_to = "value") %>%
    dplyr::filter(!is.na(value))

  p_box <- ggplot(long, aes(x = group, y = value, fill = group)) +
    geom_boxplot() +
    facet_wrap(~ Drug, ncol = 3, scales = "free_y") +
    scale_fill_manual(values = c(High = "#E64B35", Low = "#4DBBD5")) +
    geom_signif(comparisons = list(c("High", "Low")),
                map_signif_level = TRUE, test = "wilcox.test") +
    labs(x = NULL, y = "Predicted drug sensitivity") +
    theme_pub() +
    theme(legend.position = "none")
  ggsave(file.path(MAIN_FIG, "figure5d_drug_sensitivity_boxplots.pdf"), p_box,
         width = 9, height = 6, device = cairo_pdf)

  p_cor <- ggplot(long, aes(x = value, y = RS)) +
    geom_point(size = 1, alpha = 0.7) +
    geom_smooth(method = "lm", colour = "#E64B35", se = FALSE) +
    facet_wrap(~ Drug, scales = "free_x") +
    stat_cor(method = "pearson", size = 3.2) +
    labs(x = "Predicted drug sensitivity", y = "Risk score") +
    theme_pub()
  ggsave(file.path(MAIN_FIG, "figure5d_drug_sensitivity_correlation.pdf"), p_cor,
         width = 9, height = 6, device = cairo_pdf)
}
