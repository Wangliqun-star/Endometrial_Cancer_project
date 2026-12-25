
if (!exists("PROJECT_ROOT")) {
  if (!file.exists("config.R")) stop("Run scripts from the repository root.")
  source("config.R")
}
source(file.path(CODE_ROOT, "00_common.R"))
suppressPackageStartupMessages({ library(dplyr); library(tidyr) })

risk <- fread(PATHS$risk_score)
cib <- fread(PATHS$immune)
cib[, key15 := substr(sample, 1, 15)]
cib <- cib[!duplicated(key15)]

idx <- match(substr(risk$ID, 1, 15), cib$key15)
cell_cols_raw <- grep("_CIBERSORT$", names(cib), value = TRUE)
dat <- cbind(risk[, .(sample = ID, RS, group)], cib[idx, cell_cols_raw, with = FALSE])
dat <- dat[!is.na(dat$RS)]

setnames(dat, cell_cols_raw, sub("_CIBERSORT$", "", cell_cols_raw))
cell_cols <- sub("_CIBERSORT$", "", cell_cols_raw)

# ---- 1. stacked barplot of cell composition (Figure 4a) ------------------------
dat[, group := factor(group, levels = c("low", "high"))]
ord <- dat[order(RS)]$sample
long <- dat %>%
  dplyr::select(sample, RS, dplyr::all_of(cell_cols)) %>%
  tidyr::pivot_longer(cols = -c(sample, RS), names_to = "cell", values_to = "fraction")
long$sample <- factor(long$sample, levels = ord)
p_bar <- ggplot(long, aes(x = sample, y = fraction, fill = cell)) +
  geom_bar(stat = "identity", position = "stack", width = 1) +
  scale_fill_manual(values = colorRampPalette(RColorBrewer::brewer.pal(12, "Set3"))(22)) +
  labs(x = "Patients (ordered by risk score)", y = "Relative proportion") +
  theme_pub() +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
ggsave(file.path(MAIN_FIG, "figure4a_immune_composition.pdf"), p_bar,
       width = 10, height = 4.5, device = cairo_pdf)

# ---- 2. differences between risk groups (Figure 4b) ----------------------------
long2 <- long
p_box <- ggplot(long2, aes(x = cell, y = fraction, fill = group)) +
  geom_boxplot(outlier.size = 0.3, width = 0.7) +
  scale_fill_manual(values = c(low = "#4DBBD5", high = "#E64B35")) +
  labs(x = NULL, y = "Fraction") +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1))
p_box <- p_box + ggpubr::stat_compare_means(aes(group = group, label = ..p.signif..),
                                            method = "wilcox.test", hide.ns = TRUE,
                                            size = 2.8)
ggsave(file.path(MAIN_FIG, "figure4b_immune_group_diff.pdf"), p_box,
       width = 11, height = 5, device = cairo_pdf)

# ---- 3. correlation heatmap among immune cell subsets (Figure 4c) --------------
cor_mat <- cor(dat[, ..cell_cols], method = "pearson")
cor_long <- as.data.table(as.table(cor_mat))
setnames(cor_long, c("cell1", "cell2", "cor"))
p_cor <- ggplot(cor_long, aes(x = cell1, y = cell2, fill = cor)) +
  geom_tile() +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       midpoint = 0, limits = c(-1, 1)) +
  coord_fixed() +
  labs(x = NULL, y = NULL) +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1))
ggsave(file.path(MAIN_FIG, "figure4c_immune_correlation.pdf"), p_cor,
       width = 8.5, height = 7.5, device = cairo_pdf)

# ---- 4. correlation between immune cells and risk score (Figure 4d) -----------
cor_res <- rbindlist(lapply(cell_cols, function(cc) {
  ct <- suppressWarnings(cor.test(dat$RS, dat[[cc]], method = "pearson"))
  data.table(cell_type = cc, cor = unname(ct$estimate), pvalue = ct$p.value)
}))
cor_res[, q := p.adjust(pvalue, "BH")]
fwrite(cor_res, file.path(MAIN_TAB, "immune_risk_correlation.csv"))
cor_show <- cor_res[pvalue < 0.1]
if (nrow(cor_show) > 0) {
  cor_show[, cell_type := factor(cell_type, levels = cor_show[order(cor)]$cell_type)]
  p_lolli <- ggplot(cor_show, aes(x = cell_type, y = cor)) +
    geom_segment(aes(x = cell_type, xend = cell_type, y = 0, yend = cor), colour = "grey60") +
    geom_point(aes(colour = cor > 0), size = 3.5) +
    scale_colour_manual(values = c("TRUE" = "#E64B35", "FALSE" = "#4DBBD5")) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    coord_flip() +
    labs(x = NULL, y = "Correlation with risk score") +
    theme_pub() +
    theme(legend.position = "none")
  ggsave(file.path(MAIN_FIG, "figure4d_immune_risk_correlation.pdf"), p_lolli,
         width = 7, height = 5.5, device = cairo_pdf)
}
