

if (!exists("PROJECT_ROOT")) {
  if (!file.exists("config.R")) {
    stop("Run scripts from the repository root (the folder that contains config.R).")
  }
  source("config.R")
}

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(survival)
  library(patchwork)
})

# NPG-style palette used throughout the figures
PAL <- c(red = "#E64B35", blue = "#4DBBD5", teal = "#00A087", navy = "#3C5488",
         coral = "#F39B7F", sky = "#8491B4", mint = "#91D1C2", brown = "#7E6148",
         sand = "#B09C85")

# Shared figure theme: centred bold title, white background, light grey grid
theme_pub <- function(base_size = 12) {
  theme_bw(base_size = base_size) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = base_size + 1),
      plot.subtitle = element_text(hjust = 0.5, size = base_size - 1.5, colour = "grey25"),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "grey90", linewidth = 0.3),
      panel.border = element_rect(colour = "grey30", fill = NA, linewidth = 0.6),
      axis.text = element_text(colour = "grey15"),
      axis.title = element_text(colour = "grey10"),
      legend.title = element_blank(),
      legend.background = element_blank(),
      legend.key = element_blank()
    )
}

# Save a figure as PDF (cairo device); optionally also export a 300-dpi PNG
# with the same file name into DIR_FIG_PNG for response-letter composites.
save_pdf <- function(plot, path, width, height) {
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  ggsave(filename = path, plot = plot, width = width, height = height,
         units = "in", device = cairo_pdf, limitsize = FALSE)
  if (isTRUE(EXPORT_PNG)) {
    dir.create(DIR_FIG_PNG, showWarnings = FALSE, recursive = TRUE)
    ggsave(filename = file.path(DIR_FIG_PNG, sub("\\.pdf$", ".png", basename(path))),
           plot = plot, width = width, height = height, units = "in",
           dpi = PNG_DPI, bg = "white", device = ragg::agg_png)
  }
  invisible(path)
}

# Format P values: scientific notation below 0.001 (e.g. 2.13e-5), three
# decimals otherwise.
fmt_p <- function(p) {
  out <- rep("NA", length(p))
  ok <- !is.na(p)
  small <- ok & p < 1e-3
  out[small] <- sub("e-0+", "e-", sprintf("%.2e", p[small]))
  out[small] <- sub("e\\+", "e", out[small])
  out[ok & !small] <- formatC(p[ok & !small], format = "f", digits = 3)
  out
}

# Kaplan-Meier curves with log-rank P value and number-at-risk table.
# dat: data.table with columns OS_time, OS and grp ("High"/"Low").
km_pdf <- function(dat, title, file, width = 6.6, height = 5.4,
                   ylab = "Overall survival", pval_label = NULL) {
  dat <- copy(as.data.table(dat))
  dat[, grp := factor(grp, levels = c("High", "Low"))]
  fit <- survfit(Surv(OS_time, OS) ~ grp, data = dat)
  nh <- sum(dat$grp == "High")
  nl <- sum(dat$grp == "Low")
  g <- survminer::ggsurvplot(
    fit, data = dat, palette = c(PAL[["red"]], PAL[["blue"]]),
    legend.labs = c(sprintf("High (n=%d)", nh), sprintf("Low (n=%d)", nl)),
    title = title, xlab = "Time (days)", ylab = ylab,
    legend.title = "", pval = if (is.null(pval_label)) TRUE else pval_label,
    pval.size = 4.4, pval.coord = c(10, 0.12),
    conf.int = FALSE, censor = TRUE, censor.size = 2.2,
    risk.table = TRUE, risk.table.height = 0.22, risk.table.y.text = FALSE,
    risk.table.title = "Number at risk", risk.table.fontsize = 3.3,
    ggtheme = theme_pub()
  )
  g$plot <- g$plot + theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  g$table <- g$table + theme(plot.title = element_text(size = 10, face = "bold"),
                             axis.text.x = element_blank(), axis.title.x = element_blank(),
                             axis.ticks.x = element_blank(), axis.line.x = element_blank())
  combined <- g$plot / g$table + plot_layout(heights = c(3.4, 1))
  save_pdf(combined, file, width = width, height = height)
}

# Harrell C-index with a 95% confidence interval based on the concordance SE.
cindex_ci <- function(time, event, score) {
  cc <- concordance(Surv(time, event) ~ score, reverse = TRUE)
  se <- sqrt(cc$var)
  c(est = unname(cc$concordance), lo = max(0, cc$concordance - 1.96 * se),
    hi = min(1, cc$concordance + 1.96 * se))
}

# Time-dependent AUC and 95% CI at the requested time points (years).
time_auc_ci <- function(time_years, event, marker, times) {
  roc <- timeROC::timeROC(T = time_years, delta = event, marker = marker,
                          cause = 1, times = times, iid = TRUE)
  idx <- match(times, roc$times)
  auc <- unname(roc$AUC[idx])
  se  <- unname(roc$inference$vect_sd_1[idx])
  data.table(time = times, auc = auc,
             lo = pmax(0, auc - 1.96 * se), hi = pmin(1, auc + 1.96 * se))
}

# Forest plot: hazard ratios with 95% CI on the left, HR (95% CI) and P on the
# right. items must contain columns label, hr, lo, hi, p.
forest_pdf <- function(items, title, file, xlim, breaks, width = 8.4, height = NULL,
                       p_fun = fmt_p, xlab = "Hazard ratio (95% CI, log scale)",
                       label_size = 10.5, text_size = 3.3, p_x = 0.64) {
  items <- as.data.table(items)
  stopifnot(all(c("label", "hr", "lo", "hi", "p") %in% names(items)))
  if (is.null(height)) height <- max(2.3, 0.46 * nrow(items) + 1.15)
  items[, label := factor(label, levels = rev(label))]
  items[, txt := sprintf("%.2f (%.2f-%.2f)", hr, lo, hi)]
  items[, ptxt := p_fun(p)]
  p1 <- ggplot(items, aes(x = hr, y = label)) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey45", linewidth = 0.45) +
    geom_errorbar(aes(xmin = lo, xmax = hi), width = 0.22, orientation = "y",
                  colour = PAL[["navy"]], linewidth = 0.75) +
    geom_point(size = 2.7, colour = PAL[["red"]]) +
    scale_x_log10(breaks = breaks, limits = xlim) +
    labs(x = xlab, y = NULL) +
    theme_pub() +
    theme(panel.grid.major.y = element_blank(),
          axis.text.y = element_text(size = label_size, colour = "grey10"),
          plot.margin = margin(l = 18, r = 6, t = 6, b = 6))
  p2 <- ggplot(items, aes(y = label)) +
    geom_text(aes(x = 0, label = txt), hjust = 0, size = text_size) +
    geom_text(aes(x = p_x, label = ptxt), hjust = 0, size = text_size) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    labs(x = NULL, y = NULL, subtitle = "HR (95% CI)                                           P") +
    theme_void() +
    theme(plot.subtitle = element_text(hjust = 1, size = 9.2, face = "bold", colour = "grey20"),
          plot.margin = margin(l = 10, r = 6, t = 6, b = 0))
  p <- (p1 + p2) + plot_layout(widths = c(3, 1.55)) +
    plot_annotation(title = title,
                    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 13)))
  save_pdf(p, file, width = width, height = height)
}

# Read the cached analysis cohort with risk scores (written by 04_model_development).
read_analysis_cohort <- function() {
  fread(file.path(DIR_CACHE, "analysis_cohort.csv"))
}

# Read the cached expression subset (genes x samples, log2 TPM + 1).
read_expression_subset <- function() {
  e <- fread(file.path(DIR_CACHE, "expression_subset.csv"))
  m <- as.matrix(e[, -1, with = FALSE])
  rownames(m) <- e$gene
  m
}
