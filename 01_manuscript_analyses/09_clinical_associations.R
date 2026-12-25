
if (!exists("PROJECT_ROOT")) {
  if (!file.exists("config.R")) stop("Run scripts from the repository root.")
  source("config.R")
}
source(file.path(CODE_ROOT, "00_common.R"))
suppressPackageStartupMessages({
  library(dplyr)
  library(ggpubr)
  library(survival)
  library(survminer)
})

expr <- fread(PATHS$selected_expr)
info <- fread(PATHS$sample_info)
sur <- fread(PATHS$surv)
cli <- fread(PATHS$clinical)[, c("sample", "figo_stage.diagnoses",
                                 "age_at_index.demographic")]
setnames(cli, c("sample", "stage", "age"))

dat <- dplyr::inner_join(info, expr, by = "sample") %>%
  dplyr::inner_join(sur, by = "sample") %>%
  dplyr::inner_join(cli, by = "sample")

dat <- dat %>%
  dplyr::mutate(
    stage_group = dplyr::case_when(
      grepl("^Stage I($|A|B|C| )", stage) ~ "Stage I-II",
      grepl("^Stage II($|A|B| )", stage) ~ "Stage I-II",
      grepl("^Stage III", stage) ~ "Stage III-IV",
      grepl("^Stage IV", stage) ~ "Stage III-IV",
      TRUE ~ NA_character_
    ),
    age_group = dplyr::case_when(
      age < 50 ~ "<50", age >= 50 & age < 60 ~ "50-59",
      age >= 60 & age < 70 ~ "60-69", age >= 70 ~ ">=70"
    ),
    age_group = factor(age_group, levels = c("<50", "50-59", "60-69", ">=70")),
    stage_group = factor(stage_group, levels = c("Stage I-II", "Stage III-IV"))
  )
dat <- dat %>% dplyr::filter(!is.na(stage_group), !is.na(age_group))

stage_color <- c("Stage I-II" = "#4DBBD5", "Stage III-IV" = "#E64B35")
age_color <- c("<50" = "#00A087", "50-59" = "#3C5488",
               "60-69" = "#F39B7F", ">=70" = "#8491B4")

box_stage <- function(gene) {
  ggplot(dat, aes(x = stage_group, y = .data[[gene]], fill = stage_group)) +
    geom_boxplot(width = 0.6, outlier.shape = NA) +
    geom_jitter(width = 0.15, size = 0.8, alpha = 0.5) +
    stat_compare_means(method = "wilcox.test", label = "p.format") +
    scale_fill_manual(values = stage_color) +
    labs(x = "Stage", y = sprintf("%s expression (log2[TPM + 1])", gene)) +
    theme_pub() +
    theme(legend.position = "none")
}

box_age <- function(gene) {
  ggplot(dat, aes(x = age_group, y = .data[[gene]], fill = age_group)) +
    geom_boxplot(outlier.shape = NA) +
    geom_jitter(width = 0.15, size = 0.8, alpha = 0.4) +
    stat_compare_means(comparisons = list(c("<50", "50-59"), c("<50", "60-69"),
                                          c("<50", ">=70"), c("50-59", "60-69"),
                                          c("50-59", ">=70"), c("60-69", ">=70")),
                       method = "wilcox.test", label = "p.format", hide.ns = TRUE) +
    scale_fill_manual(values = age_color) +
    labs(x = "Age (years)", y = sprintf("%s expression (log2[TPM + 1])", gene)) +
    theme_pub() +
    theme(legend.position = "none")
}

for (gene in c("CENPA", "YY1")) {
  tag <- ifelse(gene == "CENPA", "figure7", "figureS")
  ggsave(file.path(MAIN_FIG, sprintf("%sb_%s_stage.pdf", tag, gene)),
         box_stage(gene), width = 5, height = 4.5, device = cairo_pdf)
  ggsave(file.path(MAIN_FIG, sprintf("%sa_%s_age.pdf", tag, gene)),
         box_age(gene), width = 5, height = 4.5, device = cairo_pdf)

  dat$OS.month <- dat$OS.time / 30
  cut <- surv_cutpoint(dat, time = "OS.month", event = "OS", variables = gene)
  dat_cut <- surv_categorize(cut)
  fit <- survfit(as.formula(paste0("Surv(OS.month, OS) ~ ", gene)), data = dat_cut)
  km <- ggsurvplot(fit, data = dat_cut, pval = TRUE, pval.method = TRUE,
                   risk.table = TRUE, conf.int = FALSE,
                   palette = c("#4DBBD5", "#E64B35"),
                   xlab = "Time (months)", ylab = "Overall survival",
                   break.time.by = 12, ggtheme = theme_pub())
  pdf(file.path(MAIN_FIG, sprintf("%sc_%s_KM.pdf", tag, gene)),
      width = 6, height = 6.5)
  print(km)
  dev.off()
}
