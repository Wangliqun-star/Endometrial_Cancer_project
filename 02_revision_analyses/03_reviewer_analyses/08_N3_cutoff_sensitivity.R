
if (!exists("PROJECT_ROOT")) source("config.R")
source(file.path(CODE_ROOT, "00_common.R"))

dat <- read_analysis_cohort()
n <- nrow(dat)
train_idx <- dat$split == "train"
test_idx  <- dat$split == "test"
cut_train <- dat$cutoff_train[1]
cut_all   <- median(dat$RS)

summarize <- function(scenario, mask, cutoff, g) {
  tt <- dat$OS_time[mask]
  ee <- dat$OS[mask]
  gg <- g[mask]
  sd <- survdiff(Surv(tt, ee) ~ gg)
  fit <- coxph(Surv(tt, ee) ~ gg)
  s <- summary(fit)
  data.table(
    scenario = scenario, cutoff = round(cutoff, 4), n = sum(mask),
    n_high = sum(gg == 1), n_low = sum(gg == 0),
    logrank_chi2 = round(unname(sd$chisq), 3),
    logrank_p = signif(pchisq(sd$chisq, df = 1, lower.tail = FALSE), 3),
    HR = round(s$conf.int[1, "exp(coef)"], 3),
    CI_low = round(s$conf.int[1, "lower .95"], 3),
    CI_high = round(s$conf.int[1, "upper .95"], 3),
    Cox_p = signif(s$coefficients[1, "Pr(>|z|)"], 3)
  )
}

g_allmedian <- as.integer(dat$RS > cut_all)
g_trainmedian <- as.integer(dat$RS > cut_train)

rows <- rbind(
  summarize("All patients, all-cohort median cutoff (post hoc)", rep(TRUE, n), cut_all, g_allmedian),
  summarize("All patients, training-median cutoff (primary)", rep(TRUE, n), cut_train, g_trainmedian),
  summarize("Training split, training-median cutoff", train_idx, cut_train, g_trainmedian),
  summarize("Internal test split, training-median cutoff (frozen)", test_idx, cut_train, g_trainmedian)
)
fwrite(rows, file.path(DIR_TABLES, "N3_cutoff_sensitivity.csv"))
print(rows)

fwrite(data.table(ID = dat$ID, split = dat$split, RS = dat$RS, cutoff_train = cut_train,
                  group_traincut = ifelse(g_trainmedian == 1, "High", "Low")),
       file.path(DIR_TABLES, "N3_split_assignment.csv"))

km_pdf(data.table(OS_time = dat$OS_time, OS = dat$OS,
                  grp = ifelse(g_allmedian == 1, "High", "Low")),
       "Overall survival by all-cohort median cutoff (sensitivity analysis)",
       file.path(DIR_FIGURES, "N3_cutoff", "km_allcohort_median.pdf"))
