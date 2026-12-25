
if (!exists("PROJECT_ROOT")) source("config.R")
source(file.path(CODE_ROOT, "00_common.R"))

d <- read_analysis_cohort()
d[, stage_f := factor(stage, levels = c("I", "II", "III", "IV"))]
d[, hist_non := as.integer(histology %in% c("Serous", "Other"))]
d[, age10 := age / 10]
d[, `:=`(stageII = as.integer(stage_f == "II"), stageIII = as.integer(stage_f == "III"),
         stageIV = as.integer(stage_f == "IV"))]
d[, `:=`(rs_z = as.numeric(scale(RS)), rs_raw = RS)]
d_complete <- d[!is.na(age) & !is.na(stage_f) & histology != ""]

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

n1 <- rbindlist(list(
  cox_tab(d, "rs_z", c(rs_z = "Risk score (per SD)"), "M1: Risk score (univariable)"),
  cox_tab(d, "rs_raw", c(rs_raw = "Risk score (per unit)"), "M1b: Risk score (per 1 unit)"),
  cox_tab(d_complete, c("age10", "stageII", "stageIII", "stageIV", "hist_non"),
          clin_lab, "M2: Clinical variables"),
  cox_tab(d_complete, c("rs_z", "age10", "stageII", "stageIII", "stageIV", "hist_non"),
          c(rs_z = "Risk score (per SD)", clin_lab), "M3: Risk score + clinical")
))
fwrite(n1, file.path(DIR_TABLES, "N1_multivariable_cox.csv"))
print(n1)

m3 <- n1[model == "M3: Risk score + clinical"]
forest_pdf(data.table(label = m3$variable, hr = m3$HR, lo = m3$CI_low, hi = m3$CI_high, p = m3$p),
           "Multivariable Cox: risk score adjusted for clinical variables (TCGA-UCEC, OS)",
           file.path(DIR_FIGURES, "N1_multivariable_cox", "forest_multivariable.pdf"),
           xlim = c(0.4, 16), breaks = c(0.5, 1, 2, 4, 8, 16), width = 8.6, height = 3.9)
