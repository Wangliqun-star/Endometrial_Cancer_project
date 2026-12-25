
if (!exists("PROJECT_ROOT")) source("config.R")
source(file.path(CODE_ROOT, "00_common.R"))

d <- read_analysis_cohort()
emat <- read_expression_subset()
sig_genes <- fread(file.path(DIR_TABLES, "signature_genes.csv"))$gene

d[, stage_f := factor(stage, levels = c("I", "II", "III", "IV"))]
d[, hist_non := as.integer(histology %in% c("Serous", "Other"))]
d[, age10 := age / 10]
d[, `:=`(stageII = as.integer(stage_f == "II"), stageIII = as.integer(stage_f == "III"),
         stageIV = as.integer(stage_f == "IV"))]

cox_tab <- function(dat, vars, labels, model) {
  fit <- coxph(Surv(OS_time, OS) ~ ., data = dat[, c("OS_time", "OS", vars), with = FALSE])
  s <- summary(fit)
  data.table(model = model,
             variable = unname(labels[rownames(s$coefficients)]),
             HR = round(s$conf.int[, "exp(coef)"], 3),
             CI_low = round(s$conf.int[, "lower .95"], 3),
             CI_high = round(s$conf.int[, "upper .95"], 3),
             p = signif(s$coefficients[, "Pr(>|z|)"], 3),
             n = fit$n, events = fit$nevent)
}

clin_lab <- c(age10 = "Age (per 10 years)", stageII = "Stage II vs I",
              stageIII = "Stage III vs I", stageIV = "Stage IV vs I",
              hist_non = "Non-endometrioid vs endometrioid")

n2 <- list()
for (g in sig_genes) {
  d[, gexpr := as.numeric(scale(emat[g, d$ID]))]
  r1 <- cox_tab(d, "gexpr", c(gexpr = g), "Univariable")
  r1[, gene := g]
  dc <- d[!is.na(age) & !is.na(stage_f) & histology != ""]
  r2 <- cox_tab(dc, c("gexpr", "age10", "stageII", "stageIII", "stageIV", "hist_non"),
                c(gexpr = g, clin_lab), "Adjusted (age, stage, histology)")
  r2[, gene := g]
  n2 <- c(n2, list(r1, r2))
}
n2 <- rbindlist(n2, use.names = TRUE)[, .(gene, model, HR, CI_low, CI_high, p, n, events)]
fwrite(n2, file.path(DIR_TABLES, "N2_7gene_cox.csv"))
print(n2)

n2u <- n2[model == "Univariable"]
forest_pdf(data.table(label = n2u$gene, hr = n2u$HR, lo = n2u$CI_low, hi = n2u$CI_high, p = n2u$p),
           "Univariable Cox of seven signature genes (per 1 SD expression, OS)",
           file.path(DIR_FIGURES, "N2_7gene_cox", "forest_7gene_univariable.pdf"),
           xlim = c(0.5, 2.2), breaks = c(0.6, 0.8, 1.0, 1.25, 1.6, 2.0), width = 8.4, height = 4.1)
