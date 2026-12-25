
if (!exists("PROJECT_ROOT")) {
  if (!file.exists("config.R")) stop("Run scripts from the repository root.")
  source("config.R")
}
suppressPackageStartupMessages({
  library(dplyr)
  library(survival)
  library(rms)
  library(regplot)
})

nomo_path <- PATHS$nomo_data
if (!file.exists(nomo_path)) {
  # Rebuild the analysis table from the clinical table, risk score, survival and
  # CENPA expression (the shipped data/result/nomo_data.rds is this table).
  risk <- fread(PATHS$risk_score)
  cli <- fread(PATHS$clinical)
  cli <- cli[, .(sample,
                 age = age_at_index.demographic,
                 stage = figo_stage.diagnoses,
                 gender = gender.demographic)]
  cenpa <- fread(PATHS$selected_expr)[, .(sample, CENPA)]
  nomo_built <- merge(risk[, .(sample = ID, OS, OS.time, riskScore = RS)], cli,
                      by = "sample") %>%
    merge(cenpa, by = "sample") %>%
    na.omit()
  nomo_path <- file.path(MAIN_OUT, "nomo_data.rds")
  saveRDS(nomo_built, nomo_path)
}
nomo_data <- readRDS(nomo_path)
nomo_data$gender <- as.factor(nomo_data$gender)
nomo_data$stage <- factor(nomo_data$stage,
                          levels = c("Stage I", "Stage II", "Stage III", "Stage IV"))

ddist <- datadist(nomo_data)
options(datadist = "ddist")

# ---- 1. risk score + age + stage ---------------------------------------------
fit_rs <- cph(Surv(OS.time, OS) ~ riskScore + age + stage,
              data = nomo_data, x = TRUE, y = TRUE, surv = TRUE)

pdf(file.path(MAIN_FIG, "figure2f_nomogram_riskscore.pdf"), width = 9, height = 6)
regplot(fit_rs, points = TRUE, plots = c("density", "no plot"),
        failtime = c(365, 730, 1095), odds = FALSE, leftlabel = TRUE,
        prfail = TRUE, showP = TRUE, droplines = TRUE,
        rank = "range", interval = "confidence", title = "Cox regression")
dev.off()

set.seed(LEGACY_SPLIT_SEED)
fit_rs_cal <- cph(Surv(OS.time, OS) ~ riskScore + age + stage,
                  data = nomo_data, x = TRUE, y = TRUE, surv = TRUE, time.inc = 365)
cal_rs <- calibrate(fit_rs_cal, cmethod = "KM", method = "boot",
                    u = 365, m = 66, B = 1000)
pdf(file.path(MAIN_FIG, "figure2g_calibration_riskscore.pdf"), width = 6, height = 6)
par(mar = c(6, 6, 3, 3))
plot(cal_rs, lwd = 1, lty = 1, conf.int = TRUE, errbar.col = "blue",
     col = "red", xlim = c(0, 1), ylim = c(0, 1),
     xlab = "Nomogram-predicted 1-year OS probability",
     ylab = "Observed 1-year OS", subtitles = FALSE)
lines(cal_rs[, c("mean.predicted", "KM")], type = "b", lwd = 2, pch = 16, col = "red")
abline(0, 1, lty = 3, lwd = 2, col = "black")
box(lwd = 1)
dev.off()

# ---- 2. CENPA + age + stage ---------------------------------------------------
fit_cenpa <- cph(Surv(OS.time, OS) ~ CENPA + age + stage,
                 data = nomo_data, x = TRUE, y = TRUE, surv = TRUE)
pdf(file.path(MAIN_FIG, "figureS_nomogram_CENPA.pdf"), width = 9, height = 6)
regplot(fit_cenpa, points = TRUE, plots = c("density", "no plot"),
        failtime = c(365, 730, 1095), odds = FALSE, leftlabel = TRUE,
        prfail = TRUE, showP = TRUE, droplines = TRUE,
        rank = "range", interval = "confidence", title = "Cox regression")
dev.off()

set.seed(LEGACY_SPLIT_SEED)
fit_cenpa_cal <- cph(Surv(OS.time, OS) ~ CENPA + age + stage,
                     data = nomo_data, x = TRUE, y = TRUE, surv = TRUE, time.inc = 365)
cal_cenpa <- calibrate(fit_cenpa_cal, cmethod = "KM", method = "boot",
                       u = 365, m = 66, B = 1000)
pdf(file.path(MAIN_FIG, "figureS_calibration_CENPA.pdf"), width = 6, height = 6)
par(mar = c(6, 6, 3, 3))
plot(cal_cenpa, lwd = 1, lty = 1, conf.int = TRUE, errbar.col = "blue",
     col = "red", xlim = c(0, 1), ylim = c(0, 1),
     xlab = "Nomogram-predicted 1-year OS probability",
     ylab = "Observed 1-year OS", subtitles = FALSE)
lines(cal_cenpa[, c("mean.predicted", "KM")], type = "b", lwd = 2, pch = 16, col = "red")
abline(0, 1, lty = 3, lwd = 2, col = "black")
box(lwd = 1)
dev.off()
