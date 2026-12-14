# Shared helpers for the simulation scripts.
#
# This file has four parts.
#   1. Setup (packages, parallel runs, output folder).
#   2. The data generator used in Scenarios 1 to 3.
#   3. The evaluation metrics.
#   4. Two simple comparison methods and the summary tables.
#
# All iPEB and PEB scores come from the installed iPEB package.

## ---- 1. Setup --------------------------------------------------------------

suppressMessages({
  library(iPEB)
  library(parallel)
})
if (utils::packageVersion("iPEB") < "0.1.1.9000") {
  stop("These scripts need iPEB 0.1.1.9000 or later. Install the revision branch.")
}

# Random numbers that give the same result in serial and parallel runs.
RNGkind("L'Ecuyer-CMRG")
.NCORES <- max(1L, parallel::detectCores() - 1L)

# Run FUN over X in parallel on macOS and Linux, and in serial on Windows.
# Each cohort sets its own seed, so both ways give the same result.
par_lapply <- function(X, FUN) {
  if (.Platform$OS.type == "windows") {
    lapply(X, FUN)
  } else {
    parallel::mclapply(X, FUN, mc.cores = .NCORES)
  }
}

# All new output files go to this folder.
OUT_DIR <- "results"
dir.create(OUT_DIR, showWarnings = FALSE)
out_file <- function(name) file.path(OUT_DIR, name)

## ---- 2. Data generator -----------------------------------------------------

# Simulate one cohort with two markers, M1 and M2.
# Returns a long data frame with these columns.
#   IDvar             subject id
#   D                 1 = case, 0 = control
#   draw_to_dx_days   days from the visit to diagnosis
#   t                 visit time in days (the negative of the days to diagnosis)
#   M1, M2            the two markers
#   composite         a fixed two-marker panel (see below)
#
# Every subject has its own baseline for each marker.
# A share of subjects has a high M2 baseline (`hi_base_frac`).
# In a case, a marker rises linearly over its last `leadA` or `leadB` days.
# By default a case rises in M1 (probability `pA`) or in M2.
# With `both_markers = TRUE` every case rises in both markers.
# `trend_sd` adds a random slope and `ar_phi` adds serial correlation.
#
# `composite` is a logistic combination of M1 and M2 that is fitted once
# and then kept fixed. It stands for a published fixed panel.
# With `dev_panel = TRUE` it is fitted on a separate simulated cohort.
simulate_cohort <- function(n_ctrl = 600, n_case = 200, K = 8, dmax = 1080, dmin = 90,
                            mu = 10, tau = 2, sd_noise = 1,
                            trend_sd = 0, ar_phi = 0,
                            hi_base_frac = 0.20, hi_base_shift = 8,
                            pA = 0.60, delta1 = 6, delta2 = 6,
                            leadA = 365, leadB = 365,
                            both_markers = FALSE, panel_weights = NULL,
                            dev_panel = FALSE, seed = 1) {
  set.seed(seed)
  ramp <- function(d2dx, lead) pmax(0, 1 - d2dx / lead)
  d2 <- round(seq(dmax, dmin, length.out = K))
  yr <- (max(d2) - d2) / 365.25
  ar_noise <- function() {
    if (ar_phi <= 0) return(rnorm(K, 0, sd_noise))
    e <- rnorm(K, 0, sd_noise * sqrt(1 - ar_phi^2)); x <- numeric(K); x[1] <- rnorm(1, 0, sd_noise)
    for (k in 2:K) x[k] <- ar_phi * x[k - 1] + e[k]; x
  }
  mk <- function(id, D) {
    b1 <- rnorm(1, mu, tau); b2 <- rnorm(1, mu, tau)
    if (runif(1) < hi_base_frac) b2 <- b2 + hi_base_shift
    s1 <- rnorm(1, 0, trend_sd); s2 <- rnorm(1, 0, trend_sd)
    M1 <- b1 + s1 * yr + ar_noise(); M2 <- b2 + s2 * yr + ar_noise()
    if (D == 1) {
      if (both_markers) {
        M1 <- M1 + delta1 * ramp(d2, leadA); M2 <- M2 + delta2 * ramp(d2, leadB)
      } else if (runif(1) < pA) M1 <- M1 + delta1 * ramp(d2, leadA)
      else                      M2 <- M2 + delta2 * ramp(d2, leadB)
    }
    data.frame(IDvar = id, D = D, draw_to_dx_days = d2, t = -d2, M1 = M1, M2 = M2)
  }
  df <- do.call(rbind, c(lapply(seq_len(n_ctrl),        function(i) mk(sprintf("c%04d", i), 0)),
                         lapply(seq_len(n_case) + n_ctrl, function(i) mk(sprintf("k%04d", i), 1))))
  df$obs_number <- ave(seq_len(nrow(df)), df$IDvar, FUN = seq_along)
  if (dev_panel) {
    dev <- simulate_cohort(n_ctrl = n_ctrl, n_case = n_case, K = K, dmax = dmax, dmin = dmin,
                           mu = mu, tau = tau, sd_noise = sd_noise, hi_base_frac = hi_base_frac,
                           hi_base_shift = hi_base_shift, both_markers = both_markers,
                           delta1 = 0, delta2 = delta2, leadA = leadA, leadB = leadB,
                           panel_weights = NULL, dev_panel = FALSE, seed = seed + 100000L)
    g <- glm(D ~ M1 + M2, family = binomial, data = dev[dev$obs_number == K, ])
    df$composite <- as.numeric(predict(g, newdata = df))
  } else if (is.null(panel_weights)) {
    g <- glm(D ~ M1 + M2, family = binomial, data = df[df$obs_number == K, ])
    df$composite <- as.numeric(predict(g, newdata = df))
  } else {
    df$composite <- panel_weights[1] * df$M1 + panel_weights[2] * df$M2
  }
  df
}

# Settings of Scenarios 1 to 3. They are defined once, here.
# ONSET is the number of days before diagnosis at which the first marker
# starts to rise. Visits before that day carry no signal.
# Scenario 1: each case rises in one marker only.
ONSET_S1 <- 365
GEN_S1 <- list(n_ctrl = 600, n_case = 200, K = 8, dmax = 1080, dmin = 90,
               hi_base_frac = 0.20, hi_base_shift = 8,
               pA = 0.60, delta1 = 6, delta2 = 6, leadA = 365, leadB = 365)
# Scenario 2: every case rises early in M1 and late in M2.
ONSET_S2 <- 730
GEN_S2 <- list(n_ctrl = 600, n_case = 200, K = 10, dmax = 1080, dmin = 30, sd_noise = 1.5,
               hi_base_frac = 0.20, hi_base_shift = 8, both_markers = TRUE,
               delta1 = 6, delta2 = 6, leadA = 730, leadB = 90, dev_panel = TRUE)
# Scenario 3: Scenario 1 with drift over time and serial correlation.
ONSET_S3 <- 365
GEN_S3 <- list(n_ctrl = 600, n_case = 200, K = 8, dmax = 1080, dmin = 90,
               mu = 10, tau = 2, sd_noise = 1, trend_sd = 1.5, ar_phi = 0.6,
               hi_base_frac = 0.20, hi_base_shift = 8,
               pA = 0.60, delta1 = 6, delta2 = 6, leadA = 365, leadB = 365)

# Split the subjects into training and test sets.
# Cases and controls are split separately. Returns the training ids.
split_ids <- function(df, train_frac = 0.7, seed = 1) {
  set.seed(seed)
  isC <- tapply(df$D, df$IDvar, max)
  cs <- names(isC)[isC == 1]
  ct <- names(isC)[isC == 0]
  c(sample(cs, round(train_frac * length(cs))), sample(ct, round(train_frac * length(ct))))
}

## ---- 3. Evaluation metrics -------------------------------------------------

# Area under a curve by the trapezoid rule.
auc_trap <- function(x, y) {
  o <- order(x)
  x <- x[o]
  y <- y[o]
  if (x[1] > 0) {
    x <- c(0, x)
    y <- c(0, y)
  }
  if (utils::tail(x, 1) < 1) {
    x <- c(x, 1)
    y <- c(y, 1)
  }
  sum(diff(x) * (utils::head(y, -1) + utils::tail(y, -1)) / 2)
}

# ROC curve used in the paper.
# The x axis is the per-visit false positive rate among control visits.
# The y axis is the share of cases with any visit above the threshold.
roc_curve <- function(score, D, ids, g = seq(0, 1, 0.02)) {
  pmx <- tapply(score, ids, max, na.rm = TRUE)
  pl <- tapply(D, ids, max)
  case <- as.numeric(pmx[names(pl)[pl == 1]])
  ctrl <- score[D == 0]
  thr <- quantile(ctrl, 1 - g, na.rm = TRUE, type = 8)
  sapply(thr, function(c) mean(case > c, na.rm = TRUE))
}
roc_auc <- function(score, D, ids, g = seq(0, 1, 0.02)) {
  auc_trap(g, roc_curve(score, D, ids, g))
}

# Subject-level AUC. Each subject gets its highest score over all visits.
auc_subject <- function(score, D, ids) {
  s <- tapply(score, ids, max, na.rm = TRUE)
  y <- tapply(D, ids, max)
  n1 <- sum(y == 1)
  n0 <- sum(y == 0)
  r <- rank(s)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# Lead time of each case in days at threshold `thr`.
# It is the time to diagnosis at the earliest visit above the threshold.
# Zero means the case was not detected. The result is named by subject id.
# With `max_days`, only visits within that many days of diagnosis count.
case_leads <- function(score, D, ids, ttd, thr, max_days = Inf) {
  ids <- as.character(ids)
  cr <- which(D == 1)
  hit <- ttd[cr] > 0 & ttd[cr] <= max_days & score[cr] > thr
  hit[is.na(hit)] <- FALSE
  days <- ifelse(hit, ttd[cr], 0)
  tapply(days, ids[cr], max)
}

# All metrics for one score.
#   score, D, ids, ttd    the rows to evaluate (usually the test rows)
#   ctrl_score, ctrl_ids  scores and ids of the training control visits
#   alpha                 target specificity
#   onset_days            days before diagnosis at which the signal starts.
#                         It is known in a simulation. Use Inf for real data.
#
# The main threshold gives per-visit specificity `alpha` on the training
# controls. Returns a named vector.
#
# Measures that count any visit before diagnosis, as in real data.
#   AUC          area under the paper's ROC curve (see roc_curve)
#   AUCsubj      subject-level AUC
#   Sens         share of cases detected
#   Lead         median lead time in years among detected cases
#   SpecVisit    per-visit specificity
#   SpecSubj     share of control subjects with no visit above the threshold
#   SensSubjCal  share of cases detected when the threshold is set to give
#                per-subject specificity `alpha` on the training controls
#
# Measures that count only visits after the signal starts (`onset_days`).
# A visit before the signal starts can only be above the threshold by chance.
#   SensSignal   share of cases detected
#   MeanLead     mean lead time in years over all cases (undetected = 0)
#   Early1       share of all cases detected at least 1 year before diagnosis
#   Early2       share of all cases detected at least 2 years before diagnosis
score_metrics <- function(score, D, ids, ttd, ctrl_score, ctrl_ids, alpha, onset_days = Inf) {
  thr <- quantile(ctrl_score, alpha, na.rm = TRUE, type = 8)
  lead <- case_leads(score, D, ids, ttd, thr)
  det <- lead > 0
  lead_signal <- case_leads(score, D, ids, ttd, thr, max_days = onset_days)

  ct <- which(D == 0)
  flagged <- tapply(score[ct] > thr, as.character(ids[ct]), function(z) any(z, na.rm = TRUE))

  ctrl_max <- tapply(ctrl_score, as.character(ctrl_ids), max, na.rm = TRUE)
  thr_subj <- quantile(ctrl_max, alpha, na.rm = TRUE, type = 8)
  lead_subj <- case_leads(score, D, ids, ttd, thr_subj)

  c(AUC = roc_auc(score, D, ids),
    AUCsubj = auc_subject(score, D, ids),
    Sens = mean(det),
    Lead = if (any(det)) median(lead[det]) / 365.25 else 0,
    SpecVisit = mean(score[ct] <= thr, na.rm = TRUE),
    SpecSubj = mean(!flagged),
    SensSubjCal = mean(lead_subj > 0),
    SensSignal = mean(lead_signal > 0),
    MeanLead = mean(lead_signal) / 365.25,
    Early1 = mean(lead_signal >= 365.25),
    Early2 = mean(lead_signal >= 730.5))
}

# Evaluate a score on the test rows of a simulated cohort.
#   score  one score per row of `df`
#   te     TRUE for test rows
#   ctr    TRUE for training control rows (they set the threshold)
eval_test <- function(score, df, te, ctr, alpha, onset_days = Inf) {
  score_metrics(score[te], df$D[te], df$IDvar[te], df$draw_to_dx_days[te],
                score[ctr], df$IDvar[ctr], alpha, onset_days)
}

# Lead time in days of each test case, with the usual per-visit threshold.
# Only visits after the signal starts count (see score_metrics).
test_leads <- function(score, df, te, ctr, alpha, onset_days = Inf) {
  thr <- quantile(score[ctr], alpha, na.rm = TRUE, type = 8)
  case_leads(score[te], df$D[te], df$IDvar[te], df$draw_to_dx_days[te], thr,
             max_days = onset_days)
}

# Compare the lead times of two methods on the cases that both detect.
# `lead_a` and `lead_b` come from case_leads() on the same cases.
# Returns the number of such cases and the mean difference (a - b) in years.
both_detected_lead <- function(lead_a, lead_b) {
  both <- lead_a > 0 & lead_b > 0
  c(BothDetected = sum(both),
    LeadDiffBoth = if (any(both)) mean(lead_a[both] - lead_b[both]) / 365.25 else NA_real_)
}

## ---- 4. Comparison methods and summary tables ------------------------------

# Two simple comparison methods that do not use the PEB layer.
# Both are logistic regressions fitted with stats::glm and its default
# settings. They are fitted on the final visit of each training subject.
#   current  uses the current marker values.
#   change   uses the current values and the change since the previous visit.
#            The change is zero at a subject's first visit.
# The score is the fitted log-odds. One threshold is used for all subjects.
# Returns a list with one score per row of `df` for each method.
baseline_scores <- function(df, tr, markers) {
  # Put the visits of each subject in time order.
  o <- order(df$IDvar, -df$draw_to_dx_days)
  x <- df[o, ]
  chg <- paste0("chg_", markers)
  for (j in seq_along(markers)) {
    x[[chg[j]]] <- ave(x[[markers[j]]], x$IDvar, FUN = function(z) c(0, diff(z)))
  }
  last <- x$draw_to_dx_days == ave(x$draw_to_dx_days, x$IDvar, FUN = min)
  fit_rows <- x$IDvar %in% tr & last

  f_current <- stats::reformulate(markers, response = "D")
  f_change <- stats::reformulate(c(markers, chg), response = "D")
  g_current <- suppressWarnings(stats::glm(f_current, family = binomial, data = x[fit_rows, ]))
  g_change <- suppressWarnings(stats::glm(f_change, family = binomial, data = x[fit_rows, ]))

  # Put the scores back in the row order of `df`.
  out <- list(current = numeric(nrow(df)), change = numeric(nrow(df)))
  out$current[o] <- suppressWarnings(as.numeric(stats::predict(g_current, newdata = x)))
  out$change[o] <- suppressWarnings(as.numeric(stats::predict(g_change, newdata = x)))
  out
}

# Run FUN for cohorts 1 to R and keep the cohorts that worked.
# The result is a list named by cohort number.
# A failed cohort is reported with its error message and then left out.
run_cohorts <- function(R, FUN) {
  runs <- par_lapply(seq_len(R), function(r) {
    tryCatch(FUN(r), error = function(e) structure(conditionMessage(e), class = "cohort_error"))
  })
  names(runs) <- seq_len(R)
  failed <- vapply(runs, function(x) {
    is.null(x) || inherits(x, "cohort_error") || inherits(x, "try-error")
  }, logical(1))
  if (any(failed)) {
    cat(sprintf("%d of %d cohorts failed. First error: %s\n", sum(failed), R,
                paste(as.character(runs[[which(failed)[1]]]), collapse = " ")))
  }
  if (all(failed)) stop("All cohorts failed.")
  runs[!failed]
}

# Stack the results of all cohorts into one array.
# `runs` is a list with one matrix per cohort (methods in rows, metrics in
# columns). The array has dimensions method, metric and cohort.
stack_runs <- function(runs) {
  arr <- simplify2array(runs)
  cohort <- if (is.null(names(runs))) seq_along(runs) else names(runs)
  dimnames(arr) <- list(method = rownames(runs[[1]]), metric = colnames(runs[[1]]),
                        cohort = cohort)
  arr
}

# Mean and standard deviation over cohorts for every method and metric.
summarize_runs <- function(arr) {
  out <- expand.grid(method = dimnames(arr)$method, metric = dimnames(arr)$metric,
                     stringsAsFactors = FALSE)
  out$mean <- NA_real_
  out$sd <- NA_real_
  out$n <- NA_integer_
  for (i in seq_len(nrow(out))) {
    v <- arr[out$method[i], out$metric[i], ]
    v <- v[is.finite(v)]
    out$mean[i] <- mean(v)
    out$sd[i] <- stats::sd(v)
    out$n[i] <- length(v)
  }
  out
}

# Mean difference and 95% interval for one set of paired values.
# The two methods are run on the same cohorts, so the values are paired.
# The interval is the usual t interval for the mean of the differences.
paired_ci <- function(d) {
  d <- d[is.finite(d)]
  n <- length(d)
  m <- mean(d)
  half <- if (n > 1) stats::qt(0.975, n - 1) * stats::sd(d) / sqrt(n) else NA_real_
  c(diff = m, lower = m - half, upper = m + half, n = n)
}

# Paired differences (reference method minus each other method) for every
# metric. Returns one row per other method and metric.
paired_diffs <- function(arr, ref) {
  others <- setdiff(dimnames(arr)$method, ref)
  out <- expand.grid(reference = ref, versus = others, metric = dimnames(arr)$metric,
                     stringsAsFactors = FALSE)
  ci <- t(vapply(seq_len(nrow(out)), function(i) {
    paired_ci(arr[ref, out$metric[i], ] - arr[out$versus[i], out$metric[i], ])
  }, numeric(4)))
  cbind(out, ci)
}

# Write the three result files of one scenario.
#   <name>_per_cohort.csv  every cohort, method and metric
#   <name>_summary.csv     mean and standard deviation over cohorts
#   <name>_paired.csv      paired differences with 95% intervals
# `ref` is the reference method, or several reference methods.
write_results <- function(arr, name, ref) {
  long <- as.data.frame.table(arr, responseName = "value", stringsAsFactors = FALSE)
  utils::write.csv(long, out_file(paste0(name, "_per_cohort.csv")), row.names = FALSE)
  smry <- summarize_runs(arr)
  utils::write.csv(smry, out_file(paste0(name, "_summary.csv")), row.names = FALSE)
  paired <- do.call(rbind, lapply(ref, function(r) paired_diffs(arr, r)))
  utils::write.csv(paired, out_file(paste0(name, "_paired.csv")), row.names = FALSE)
  invisible(list(summary = smry, paired = paired))
}

# Print a table of "mean (sd)" with methods in rows and metrics in columns.
print_summary <- function(arr, metrics = dimnames(arr)$metric) {
  m <- apply(arr[, metrics, , drop = FALSE], c(1, 2), mean, na.rm = TRUE)
  s <- apply(arr[, metrics, , drop = FALSE], c(1, 2), stats::sd, na.rm = TRUE)
  tab <- matrix(sprintf("%.3f (%.3f)", m, s), nrow(m), dimnames = dimnames(m))
  print(tab, quote = FALSE)
  invisible(tab)
}

# Print the paired differences for a few metrics.
print_paired <- function(paired, metrics) {
  p <- paired[paired$metric %in% metrics, ]
  p$text <- sprintf("%+.3f (%+.3f to %+.3f)", p$diff, p$lower, p$upper)
  print(p[, c("reference", "versus", "metric", "text")], row.names = FALSE)
  invisible(p)
}

# Compare the new means with the means in the submitted paper.
# `old_file` is a result file of the old scripts (reproduce_*_means.csv).
# `map` gives the old method name for each new method name.
# These methods did not change, so the old and new numbers should agree.
compare_with_submitted <- function(arr, old_file, map) {
  if (!file.exists(old_file)) {
    cat("The old result file", old_file, "was not found. No comparison was made.\n")
    return(invisible(NULL))
  }
  old <- utils::read.csv(old_file, stringsAsFactors = FALSE)
  m <- apply(arr, c(1, 2), mean, na.rm = TRUE)
  out <- data.frame(method = names(map), row.names = NULL)
  for (k in c("AUC", "Sens", "Lead")) {
    out[[paste0(k, "_submitted")]] <- old[[paste0(k, "_mean")]][match(unname(map), old$method)]
    out[[paste0(k, "_now")]] <- m[names(map), k]
  }
  d <- abs(c(out$AUC_now - out$AUC_submitted, out$Sens_now - out$Sens_submitted,
             out$Lead_now - out$Lead_submitted))
  cat("\nCheck against the submitted paper (these methods did not change)\n")
  print(format(out, digits = 4), row.names = FALSE)
  cat(sprintf("Largest difference: %.2g. %s\n", max(d),
              if (max(d) < 1e-6) "The numbers agree." else "The numbers differ. Please check."))
  if (length(dimnames(arr)$cohort) < 200) {
    cat("Note: fewer cohorts than the submitted run (200), so small differences are expected.\n")
  }
  invisible(out)
}

# Save the R and package versions used for a run.
write_session <- function(name) {
  writeLines(utils::capture.output(utils::sessionInfo()), out_file(paste0(name, "_session.txt")))
}
