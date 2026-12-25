

if (!exists("PROJECT_ROOT")) source("config.R")
source(file.path(CODE_ROOT, "00_common.R"))

dat <- read_analysis_cohort()
rs <- dat$RS
emat <- read_expression_subset()

gmt_txt <- fread(PATHS$gmt, sep = "\n", header = FALSE)[[1]]
gmt_list <- lapply(strsplit(gmt_txt, "\t"), function(x) x[-c(1, 2)])
names(gmt_list) <- vapply(strsplit(gmt_txt, "\t"), `[`, character(1), 1)

zvec <- function(v) {
  s <- sd(v)
  if (is.na(s) || s == 0) return(rep(0, length(v)))
  (v - mean(v)) / s
}
score_set <- function(setname) {
  gs <- intersect(gmt_list[[setname]], rownames(emat))
  Zs <- t(apply(emat[gs, , drop = FALSE], 1, zvec))
  list(score = colMeans(Zs), n = length(gs))
}
gly <- score_set("HALLMARK_GLYCOLYSIS")
e2f <- score_set("HALLMARK_E2F_TARGETS")
g2m <- score_set("HALLMARK_G2M_CHECKPOINT")
gly_s <- gly$score
e2f_s <- e2f$score
g2m_s <- g2m$score
prolif <- (zvec(e2f_s) + zvec(g2m_s)) / 2
cat("gene counts: glycolysis", gly$n, "E2F", e2f$n, "G2M", g2m$n, "\n")

cor_row <- function(pair, x, y) {
  pt <- cor.test(x, y, method = "pearson")
  st <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
  data.table(pair = pair, pearson_r = round(unname(pt$estimate), 3),
             pearson_p = signif(pt$p.value, 3), spearman_r = round(unname(st$estimate), 3))
}
rows <- rbindlist(list(
  cor_row("RS vs HALLMARK_GLYCOLYSIS score", rs, gly_s),
  cor_row("RS vs HALLMARK_E2F_TARGETS score", rs, e2f_s),
  cor_row("RS vs HALLMARK_G2M_CHECKPOINT score", rs, g2m_s),
  cor_row("RS vs proliferation score (E2F+G2M mean)", rs, prolif),
  cor_row("HALLMARK_GLYCOLYSIS vs proliferation score", gly_s, prolif)
))

n <- length(rs)
partial_r <- function(x, y, z) {
  rxy <- cor(x, y)
  rxz <- cor(x, z)
  ryz <- cor(y, z)
  r <- (rxy - rxz * ryz) / sqrt((1 - rxz^2) * (1 - ryz^2))
  tval <- r * sqrt((n - 3) / (1 - r^2))
  p <- 2 * pt(abs(tval), df = n - 3, lower.tail = FALSE)
  list(r = unname(r), p = p)
}
pc1 <- partial_r(rs, gly_s, prolif)
pc2 <- partial_r(rs, prolif, gly_s)
rows <- rbindlist(list(
  rows,
  data.table(pair = "RS vs HALLMARK_GLYCOLYSIS | proliferation (partial r)",
             pearson_r = round(pc1$r, 3), pearson_p = signif(pc1$p, 3), spearman_r = NA_real_),
  data.table(pair = "RS vs proliferation | HALLMARK_GLYCOLYSIS (partial r)",
             pearson_r = round(pc2$r, 3), pearson_p = signif(pc2$p, 3), spearman_r = NA_real_)
))

fit <- lm(scale(rs) ~ scale(gly_s) + scale(prolif))
sf <- summary(fit)
r2 <- sf$r.squared
rows <- rbindlist(list(
  rows,
  data.table(pair = "Multiple regression (std.): RS ~ glycolysis + proliferation",
             pearson_r = round(r2, 3), pearson_p = NA_real_, spearman_r = NA_real_)
))
fwrite(rows, file.path(DIR_TABLES, "N6_glycolysis_proliferation_corr.csv"))

reg <- data.table(
  term = c("Glycolysis score (per SD)", "Proliferation score (per SD)", "Model R2"),
  beta = round(c(sf$coefficients[2, 1], sf$coefficients[3, 1], r2), 3),
  se   = c(round(sf$coefficients[2, 2], 3), round(sf$coefficients[3, 2], 3), NA),
  t    = c(round(sf$coefficients[2, 3], 2), round(sf$coefficients[3, 3], 2), NA),
  p    = c(signif(sf$coefficients[2, 4], 3), signif(sf$coefficients[3, 4], 3), NA)
)
fwrite(reg, file.path(DIR_TABLES, "N6_glycolysis_proliferation_regression.csv"))
print(rows)
print(reg)

# ---- Figure: risk score vs HALLMARK_GLYCOLYSIS score ---------------------------
sc <- data.table(gly = gly_s, rs = rs,
                 group = factor(ifelse(dat$group == "High", "High risk", "Low risk"),
                                levels = c("High risk", "Low risk")))
pt <- cor.test(rs, gly_s, method = "pearson")
p_scatter <- ggplot(sc, aes(x = gly, y = rs)) +
  geom_point(aes(colour = group), alpha = 0.55, size = 1.5) +
  geom_smooth(aes(group = 1), method = "lm", formula = y ~ x, se = TRUE,
              colour = "grey20", fill = "grey75", linewidth = 0.7, alpha = 0.35) +
  scale_colour_manual(values = c(`High risk` = PAL[["red"]], `Low risk` = PAL[["blue"]])) +
  labs(title = "Risk score vs HALLMARK glycolysis score",
       subtitle = sprintf("Pearson r = %.3f, P = %s", unname(pt$estimate), fmt_p(pt$p.value)),
       x = "HALLMARK_GLYCOLYSIS score (mean z)", y = "Risk score") +
  guides(colour = guide_legend(title = "Risk group", override.aes = list(alpha = 1, size = 2.4))) +
  theme_pub() +
  theme(legend.title = element_text(size = 10), legend.position = "right",
        panel.grid.major = element_line(colour = "grey92", linewidth = 0.3))
save_pdf(p_scatter,
         file.path(DIR_FIGURES, "N6_glycolysis_prolif", "scatter_RS_vs_HALLMARK_GLYCOLYSIS.pdf"),
         width = 6.2, height = 4.6)

# ---- Figure: Pearson correlation bar chart --------------------------------------
bd <- data.table(
  pair = factor(c("RS vs Glycolysis", "RS vs E2F targets", "RS vs G2M checkpoint",
                  "RS vs Proliferation", "Glycolysis vs Proliferation"),
                levels = rev(c("RS vs Glycolysis", "RS vs E2F targets", "RS vs G2M checkpoint",
                               "RS vs Proliferation", "Glycolysis vs Proliferation"))),
  r = rows$pearson_r[1:5],
  type = c(rep("Risk score", 4), "Glycolysis vs proliferation")
)
p_bar <- ggplot(bd, aes(x = r, y = pair, fill = type)) +
  geom_col(width = 0.62) +
  geom_text(aes(label = sprintf("%.3f", r)), hjust = -0.25, size = 3.3, colour = "grey15") +
  scale_fill_manual(values = c(`Risk score` = PAL[["red"]],
                               `Glycolysis vs proliferation` = PAL[["teal"]])) +
  scale_x_continuous(limits = c(0, 1.02), breaks = seq(0, 1, 0.2),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(title = "Pearson correlations of signature and proliferation scores",
       x = "Pearson r", y = NULL) +
  theme_pub() +
  theme(panel.grid.major.y = element_blank(), legend.position = "bottom",
        legend.title = element_blank(), legend.text = element_text(size = 10))
save_pdf(p_bar, file.path(DIR_FIGURES, "N6_glycolysis_prolif", "bar_pearson_correlations.pdf"),
         width = 7.2, height = 4.0)
