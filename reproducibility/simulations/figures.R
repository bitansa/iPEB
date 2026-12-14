# Figures for the simulation results.
#
# The scenario scripts call these functions at the end of a run.
# make_figures.R calls the same functions on the saved result files, so a
# figure can be redrawn in seconds without running a simulation again.
#
# Source sim_helpers.R before this file. It provides out_file(),
# auc_trap() and simulate_cohort().
#
# To change the size or fonts of every figure, edit FIG below.

FIG <- list(
  res = 300,          # resolution in dots per inch
  width = 2600,       # default width in pixels
  height = 2200,      # default height in pixels
  cex_lab = 1.8,      # axis titles
  cex_axis = 1.6,     # axis numbers
  cex_main = 1.7,     # figure title
  cex_text = 1.5,     # numbers above the bars
  cex_label = 1.4,    # method names below the bars
  cex_legend = 1.6)   # legend

# Turn the result array of a scenario into a long table with the columns
# method, metric, cohort and value. This is the format of <name>_per_cohort.csv.
long_table <- function(arr) {
  as.data.frame.table(arr, responseName = "value", stringsAsFactors = FALSE)
}

# Mean and Monte Carlo standard error of one metric for each method.
# `long` is a long table (see long_table).
metric_means <- function(long, metric) {
  x <- long[long$metric == metric & is.finite(long$value), ]
  list(mean = tapply(x$value, x$method, mean),
       se = tapply(x$value, x$method, function(v) stats::sd(v) / sqrt(length(v))))
}

# Bar chart of one metric with error bars of plus or minus one Monte Carlo
# standard error. The value is written above each bar.
#   file         output file name (in the results folder)
#   methods      methods to show, in this order
#   labels       names shown below the bars
#   note_metric  optional second metric written below the names
fig_bars <- function(file, long, metric, methods, labels, cols, ylab, main = "",
                     note_metric = NULL, note_label = "Sensitivity",
                     width = FIG$width, height = FIG$height) {
  st <- metric_means(long, metric)
  m <- st$mean[methods]
  se <- st$se[methods]
  se[!is.finite(se)] <- 0
  top <- m + se
  grDevices::png(out_file(file), width = width, height = height, res = FIG$res)
  on.exit(grDevices::dev.off())
  graphics::par(mar = c(if (is.null(note_metric)) 7 else 8.5, 5, if (nzchar(main)) 3 else 2, 1),
                cex.lab = FIG$cex_lab, cex.axis = FIG$cex_axis, cex.main = FIG$cex_main)
  bp <- graphics::barplot(m, names.arg = rep("", length(m)), col = cols, ylab = ylab,
                          main = main, ylim = c(0, max(top) * 1.2))
  graphics::arrows(bp, m - se, bp, top, angle = 90, code = 3, length = 0.06, lwd = 1.6)
  graphics::text(bp, top, sprintf("%.2f", m), pos = 3, cex = FIG$cex_text)
  graphics::text(bp, graphics::par("usr")[3] - 0.03 * diff(graphics::par("usr")[3:4]),
                 labels = labels, xpd = TRUE, adj = c(0.5, 1), cex = FIG$cex_label)
  if (!is.null(note_metric)) {
    s <- metric_means(long, note_metric)$mean[methods]
    graphics::mtext(sprintf("%s:  %s", note_label, paste(sprintf("%.2f", s), collapse = "     ")),
                    side = 1, line = 7, cex = FIG$cex_label)
  }
  invisible(file)
}

## ---- Scenario 1 ---------------------------------------------------------------

# Mean test ROC curve of PEB and iPEB.
# `roc` has the columns fpr, PEB and iPEB (see S1_mean_ROC.csv).
fig_S1_roc <- function(roc) {
  grDevices::png(out_file("S1_ROC.png"), width = 2400, height = 2000, res = FIG$res)
  on.exit(grDevices::dev.off())
  graphics::par(mar = c(5, 5, 3, 1), cex.lab = FIG$cex_lab, cex.axis = FIG$cex_axis,
                cex.main = FIG$cex_main)
  graphics::plot(roc$fpr, roc$iPEB, type = "l", lwd = 3, col = "#db2777",
                 xlab = "1 - specificity", ylab = "Sensitivity",
                 main = "Scenario 1: mean ROC curve")
  graphics::lines(roc$fpr, roc$PEB, lwd = 3, col = "#2563eb")
  graphics::abline(0, 1, lty = 3, col = "grey60")
  graphics::legend("bottomright", bty = "n", lwd = 3, cex = FIG$cex_legend,
                   col = c("#2563eb", "#db2777"),
                   legend = sprintf("%-5s AUC %.3f", c("PEB", "iPEB"),
                                    c(auc_trap(roc$fpr, roc$PEB), auc_trap(roc$fpr, roc$iPEB))))
  invisible("S1_ROC.png")
}

## ---- Scenario 2 ---------------------------------------------------------------

# Mean lead time over all cases, with the sensitivity below the bars.
fig_S2_leadtime <- function(long) {
  fig_bars("S2_leadtime.png", long, "MeanLead",
           methods = c("PEB", "PEB M1", "PEB M2", "iPEB (sensitivity)", "iPEB (lead time)"),
           labels = c("PEB", "PEB M1", "PEB M2", "iPEB\nsensitivity", "iPEB\nlead time"),
           cols = c("#2563eb", "#60a5fa", "#a5b4fc", "#f9a8d4", "#db2777"),
           ylab = "Mean lead time over all cases (years)",
           note_metric = "Sens", width = 2800)
}

# Mean marker levels of the cases before diagnosis. It uses one simulated
# cohort with the Scenario 2 settings `gen`.
fig_S2_trajectories <- function(gen) {
  dfx <- do.call(simulate_cohort, c(gen, seed = 1))
  cs <- dfx[dfx$D == 1, ]
  m1 <- tapply(cs$M1, cs$draw_to_dx_days, mean)
  m2 <- tapply(cs$M2, cs$draw_to_dx_days, mean)
  xx <- as.numeric(names(m1)) / 365.25
  grDevices::png(out_file("S2_trajectories.png"), width = FIG$width, height = FIG$height,
                 res = FIG$res)
  on.exit(grDevices::dev.off())
  graphics::par(mar = c(5, 5, 3, 1), cex.lab = FIG$cex_lab, cex.axis = FIG$cex_axis,
                cex.main = FIG$cex_main)
  graphics::plot(xx, m1, type = "b", pch = 16, lwd = 2.5, col = "#2563eb",
                 xlim = rev(range(xx)), ylim = range(m1, m2),
                 xlab = "Years before diagnosis", ylab = "Mean marker level (cases)",
                 main = "Mean case marker trajectories")
  graphics::lines(xx, m2, type = "b", pch = 17, lwd = 2.5, col = "#db2777")
  graphics::legend("topright", c("M1 (rises early)", "M2 (rises late)"),
                   col = c("#2563eb", "#db2777"), pch = c(16, 17), lwd = 2.5, bty = "n",
                   cex = FIG$cex_legend)
  invisible("S2_trajectories.png")
}

## ---- Scenario 3 ---------------------------------------------------------------

# Sensitivity of the three layer choices.
fig_S3_sensitivity <- function(long) {
  fig_bars("S3_sensitivity.png", long, "Sens",
           methods = c("PEB (intercept, i.i.d.)", "iPEB (intercept, i.i.d.)", "iPEB (slope + OU)"),
           labels = c("PEB\nintercept\ni.i.d.", "iPEB\nintercept\ni.i.d.", "iPEB\nslope\nOU"),
           cols = c("grey60", "#93c5fd", "#db2777"),
           ylab = "Sensitivity at 95% specificity", height = 2100)
}

# Marker M1 of eight healthy subjects over time. It uses one simulated cohort
# with the Scenario 3 settings `gen`.
fig_S3_trajectories <- function(gen) {
  dfx <- do.call(simulate_cohort, c(gen, seed = 1))
  d2max <- max(dfx$draw_to_dx_days)
  set.seed(1)
  ex <- sample(unique(dfx$IDvar[dfx$D == 0]), 8)
  sub <- dfx[dfx$IDvar %in% ex, ]
  grDevices::png(out_file("S3_trajectories.png"), width = FIG$width, height = FIG$height,
                 res = FIG$res)
  on.exit(grDevices::dev.off())
  graphics::par(mar = c(5, 5, 3, 1), cex.lab = FIG$cex_lab, cex.axis = FIG$cex_axis,
                cex.main = FIG$cex_main)
  graphics::plot(NA, xlim = c(0, d2max / 365.25), ylim = range(sub$M1),
                 xlab = "Time from first visit (years)", ylab = "Marker M1 (healthy subjects)",
                 main = "Example healthy trajectories")
  cols <- grDevices::hcl.colors(length(ex), "Dark 3")
  for (k in seq_along(ex)) {
    s <- dfx[dfx$IDvar == ex[k], ]
    o <- order(s$draw_to_dx_days, decreasing = TRUE)
    graphics::lines((d2max - s$draw_to_dx_days[o]) / 365.25, s$M1[o], type = "b",
                    pch = 16, lwd = 1.8, col = cols[k])
  }
  invisible("S3_trajectories.png")
}

## ---- Scenario 4 ---------------------------------------------------------------

# Sensitivity of PEB and iPEB under uneven visit spacing.
fig_S4_sensitivity <- function(long) {
  fig_bars("S4_sensitivity.png", long, "Sens",
           methods = c("PEB (ignores gaps)", "iPEB (uses gaps)"),
           labels = c("PEB\nignores gaps", "iPEB\nuses gaps"),
           cols = c("grey60", "#db2777"),
           ylab = "Sensitivity at 95% specificity",
           main = "Detection under uneven visit spacing", height = 2000)
}

## ---- Factorial study ----------------------------------------------------------

# Mean sensitivity over all 48 cells for each method.
# `smry` is the table in factorial_summary.csv.
fig_factorial <- function(smry) {
  s <- smry[smry$metric == "Sens", ]
  m_all <- tapply(s$mean, s$method, mean)
  ord <- c("Best single marker (by sensitivity)", "Equal weights", "PCA-1",
           "Logistic (current)", "Logistic (current + change)", "iPEB (sensitivity)")
  labs <- c("Best single\nmarker", "Equal\nweights", "PCA-1", "Logistic\ncurrent",
            "Logistic\ncurrent +\nchange", "iPEB")
  m <- m_all[ord]
  grDevices::png(out_file("factorial_summary.png"), width = 3000, height = 2400, res = FIG$res)
  on.exit(grDevices::dev.off())
  graphics::par(mar = c(8, 5, 1.5, 1), cex.lab = FIG$cex_lab, cex.axis = FIG$cex_axis,
                cex.main = FIG$cex_main)
  bp <- graphics::barplot(m, col = c("grey65", "#60a5fa", "#a78bfa", "#fcd34d", "#fbbf24", "#db2777"),
                          names.arg = rep("", length(ord)),
                          ylab = "Sensitivity at 95% specificity", ylim = c(0, max(m) * 1.25))
  graphics::text(bp, m, sprintf("%.3f", m), pos = 3, cex = FIG$cex_text)
  graphics::text(bp, graphics::par("usr")[3] - 0.03 * diff(graphics::par("usr")[3:4]),
                 labels = labs, xpd = TRUE, adj = c(0.5, 1), cex = FIG$cex_label)
  invisible("factorial_summary.png")
}
