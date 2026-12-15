# Factorial study with 48 settings (cells).
#
# The cells combine four settings.
#   Number of markers: 5 or 10.
#   Correlation between markers: low, high or block.
#   Share of markers with signal: 0.4 or 0.6.
#   Noise model: normal, t with 5 degrees of freedom, serial correlation,
#   or log-normal.
#
# Methods compared.
#   Best single marker            the best single marker through the layer.
#                                 It is chosen on the training data, once by
#                                 sensitivity and once by mean lead time.
#   Equal weights                 all innovations added with the same weight
#   PCA-1                         first principal component of the innovations
#   Logistic (current)            logistic regression on the current values
#   Logistic (current + change)   also uses the change since the previous visit
#   iPEB (sensitivity)            learned weights, sensitivity objective
#   iPEB (lead time)              learned weights, lead-time objective
#
# Each method is compared with iPEB on the same simulated cohorts.
# The script reports the mean paired difference and its 95% interval per cell.
# iPEB is "better" in a cell if the whole interval is above zero.
# iPEB is "worse" in a cell if the whole interval is below zero.
#
# The markers start to rise 12 months before diagnosis. The measures
# SensSignal and MeanLead count only visits after that day.
#
# With six visits and 95% per-visit specificity, about one case in four is
# flagged by chance alone. SensSubjCal sets the threshold for 95% per-subject
# specificity instead, so chance detection is 5%.
#
# This is the long simulation. With R_MC = 100 it can take many hours.
# Set R_MC <- 20 for a quick check.
# Each finished cell is saved in results/ as factorial_cell_*.rds. If the run
# is stopped, run the script again and it continues from the first unfinished
# cell. Delete those files to start over.
#
# Output in results/: factorial_per_cohort.csv, factorial_summary.csv,
# factorial_paired.csv, factorial_counts.csv, factorial_summary.png and
# factorial_session.txt.
# Run from this folder:  source("reproduce_factorial.R")

source("sim_helpers.R")
source("figures.R")

## ---- Data generator with p markers -----------------------------------------
# The noise standard deviations and the marker baselines differ by marker.
# `corr` sets the correlation between markers.
# `spar` is the share of markers that rise in cases.
# `misspec` changes the noise model.
# In a case the informative markers rise over the last `W0_months` months.
# With `irregular = TRUE` the gaps between visits are 6 or 12 months.
simulate_p <- function(n_ctrl = 800, n_case = 200, p = 5, K = 6, dmax = 1080, dmin = 90,
                       tau = NULL, sigma = NULL, corr = "low", spar = 0.4, delta = 0.4,
                       W0_months = 12, trend_sd = 0, ar_phi = 0, misspec = "none",
                       irregular = TRUE, seed = 1) {
  set.seed(seed)
  if (is.null(tau))   tau   <- runif(p, 0.3, 0.8)
  if (is.null(sigma)) sigma <- runif(p, 0.5, 1.0)
  Rho <- switch(corr,
    low   = 0.2^abs(outer(1:p, 1:p, "-")),
    high  = 0.7^abs(outer(1:p, 1:p, "-")),
    block = { h <- ceiling(p / 2); m <- matrix(0.2, p, p)
              m[1:h, 1:h] <- 0.7; m[(h + 1):p, (h + 1):p] <- 0.7; diag(m) <- 1; m },
    diag(p))
  Sig <- diag(sigma) %*% Rho %*% diag(sigma) + diag(1e-6, p); Lc <- chol(Sig)
  nD  <- max(1, round(spar * p)); Dset <- sort(sample(p, nD))
  del <- numeric(p); del[Dset] <- runif(nD, 0.6 * delta, 1.4 * delta) * sigma[Dset]
  W0d <- W0_months * 30.4375
  reg_d2 <- round(seq(dmax, dmin, length.out = K))
  make_sched <- function() {
    if (!irregular) return(reg_d2)
    g <- sample(c(183, 365), K - 1, replace = TRUE)
    cum <- cumsum(c(0, g)); round(dmax - cum * (dmax - dmin) / cum[length(cum)])
  }
  resid <- function(d2v) {
    Z  <- if (misspec == "t5") matrix(rt(K * p, 5) / sqrt(5 / 3), K, p) else matrix(rnorm(K * p), K, p)
    gy <- c(0, abs(diff(d2v)) / 365.25)
    if (misspec == "ar1") for (j in 1:p) { x <- Z[, j]
      for (k in 2:K) { r <- 0.4^gy[k]; x[k] <- r * x[k - 1] + sqrt(1 - r^2) * Z[k, j] }; Z[, j] <- x }
    if (ar_phi > 0)       for (j in 1:p) { x <- Z[, j]
      for (k in 2:K) { r <- ar_phi^gy[k]; x[k] <- r * x[k - 1] + sqrt(1 - r^2) * Z[k, j] }; Z[, j] <- x }
    E <- Z %*% Lc
    if (misspec == "lognormal") { E <- exp(E); E <- sweep(E, 2, colMeans(E), "-")
      E <- sweep(E, 2, pmax(apply(E, 2, sd), 1e-8), "/") %*% diag(sigma) }
    E
  }
  mk <- function(id, D) {
    b <- rnorm(p, 0, tau); s <- rnorm(p, 0, trend_sd)
    d2 <- make_sched(); yr <- (max(d2) - d2) / 365.25
    rr <- pmax(0, 1 - d2 / W0d)
    Y <- sweep(resid(d2), 2, b, "+") + outer(yr, s)
    if (D == 1) Y <- Y + outer(rr, del)
    data.frame(IDvar = id, D = D, draw_to_dx_days = d2, t = -d2,
               stats::setNames(as.data.frame(Y), paste0("M", 1:p)))
  }
  do.call(rbind, c(lapply(1:n_ctrl,           function(i) mk(sprintf("c%05d", i), 0)),
                   lapply((1:n_case) + n_ctrl, function(i) mk(sprintf("k%05d", i), 1))))
}

## ---- Scores of all methods -------------------------------------------------
# Returns a list with one score per row of `df` for each method.
# `marg` holds one score per single marker.
score_all_p <- function(df, tr, markers, spec, ar1, use_slope) {
  slope <- if (use_slope) "on" else "off"
  innov <- if (ar1) "ar1" else "iid"
  p <- length(markers)
  R <- ipeb_innovations(df, markers, reference_ids = tr, id = "IDvar", case = "D",
                        time = "t", slope = slope, innovation = innov)
  ctr <- df$IDvar %in% tr & df$D == 0

  # Equal weights.
  eqw <- as.numeric(R %*% rep(1, p)) / sqrt(p)

  # First principal component of the training control innovations.
  Rc <- R[ctr, , drop = FALSE]
  Rc <- Rc[stats::complete.cases(Rc), , drop = FALSE]
  v <- tryCatch(abs(prcomp(Rc, center = TRUE, scale. = FALSE)$rotation[, 1]),
                error = function(e) rep(1, p))
  v <- v / sqrt(sum(v^2))
  pca1 <- as.numeric(R %*% v)

  # iPEB under both objectives. The sensitivity fit comes first.
  train_df <- df[df$IDvar %in% tr, ]
  fit_s <- ipeb(train_df, markers, id = "IDvar", case = "D", time = "t", time_to_dx = "draw_to_dx_days",
                objective = "sensitivity", alpha = spec, slope = slope, innovation = innov)
  fit_l <- ipeb(train_df, markers, id = "IDvar", case = "D", time = "t", time_to_dx = "draw_to_dx_days",
                objective = "leadtime", alpha = spec, slope = slope, innovation = innov,
                sens_floor = SENS_FLOOR)

  base <- baseline_scores(df, tr, markers)

  list(marg = lapply(1:p, function(j) R[, j]), EqualW = eqw, PCA1 = pca1,
       LogCurrent = base$current, LogChange = base$change,
       iPEB_sens = predict(fit_s, df), iPEB_lead = predict(fit_l, df))
}

## ---- One simulated cohort (75/25 split) ------------------------------------
# Returns a matrix with methods in rows and metrics in columns.
METRICS <- c("Sens", "SensSubjCal", "SensSignal", "Lead", "MeanLead", "SpecSubj")
run_one_p <- function(df, markers, spec, ar1, use_slope, seed) {
  set.seed(seed)
  isC <- tapply(df$D, df$IDvar, max)
  cs <- names(isC)[isC == 1]
  ct <- names(isC)[isC == 0]
  tr <- c(sample(cs, round(.75 * length(cs))), sample(ct, round(.75 * length(ct))))
  te  <- !(df$IDvar %in% tr)
  itr <- df$IDvar %in% tr
  ctr <- itr & df$D == 0
  S <- score_all_p(df, tr, markers, spec, ar1, use_slope)
  ev <- function(s, rows) eval_test(s, df, rows, ctr, spec, ONSET)[METRICS]

  # Best single marker, chosen on the training data.
  # One choice is made for sensitivity and one for mean lead time.
  marg_tr <- vapply(S$marg, function(s) ev(s, itr), numeric(length(METRICS)))
  jS <- which.max(marg_tr["Sens", ])
  jL <- which.max(marg_tr["MeanLead", ])

  rbind(`Best single marker (by sensitivity)` = ev(S$marg[[jS]], te),
        `Best single marker (by lead time)` = ev(S$marg[[jL]], te),
        `Equal weights` = ev(S$EqualW, te),
        `PCA-1` = ev(S$PCA1, te),
        `Logistic (current)` = ev(S$LogCurrent, te),
        `Logistic (current + change)` = ev(S$LogChange, te),
        `iPEB (sensitivity)` = ev(S$iPEB_sens, te),
        `iPEB (lead time)` = ev(S$iPEB_lead, te))
}

# Run all cohorts of one cell and stack the results.
run_cell <- function(R, gen_args, markers, spec, ar1, use_slope) {
  acc <- run_cohorts(R, function(r) {
    df <- do.call(simulate_p, c(gen_args, seed = r))
    run_one_p(df, markers, spec, ar1, use_slope, seed = 100 + r)
  })
  stack_runs(acc)
}

## ---- The 48 cells ----------------------------------------------------------
R_MC       <- 100      # cohorts per cell (the paper uses 100)
SPEC       <- 0.95     # target per-visit specificity
SENS_FLOOR <- 0.90     # sensitivity floor of the lead-time objective
W0_MONTHS  <- 12       # the markers start to rise 12 months before diagnosis
ONSET      <- W0_MONTHS * 30.4375
grid <- expand.grid(corr = c("low", "high", "block"), spar = c(0.4, 0.6),
                    misspec = c("none", "t5", "ar1", "lognormal"), stringsAsFactors = FALSE)

# Comparisons that are reported. Each row is: iPEB version, other method, metric.
SENS_VS <- c("Best single marker (by sensitivity)", "Equal weights", "PCA-1",
             "Logistic (current)", "Logistic (current + change)")
LEAD_VS <- c("Best single marker (by lead time)", "Equal weights", "PCA-1",
             "Logistic (current)", "Logistic (current + change)")
comparisons <- rbind(
  data.frame(reference = "iPEB (sensitivity)", versus = SENS_VS, metric = "Sens"),
  data.frame(reference = "iPEB (sensitivity)", versus = SENS_VS, metric = "SensSubjCal"),
  data.frame(reference = "iPEB (sensitivity)", versus = SENS_VS, metric = "SensSignal"),
  data.frame(reference = "iPEB (lead time)", versus = LEAD_VS, metric = "MeanLead"),
  data.frame(reference = "iPEB (lead time)", versus = "iPEB (sensitivity)",
             metric = c("Sens", "SensSubjCal", "MeanLead")),
  stringsAsFactors = FALSE)

per_cohort <- list()
summary_rows <- list()
paired_rows <- list()
for (P in c(5, 10)) {
  MK <- paste0("M", 1:P)
  for (i in seq_len(nrow(grid))) {
    g  <- grid[i, ]
    ga <- list(n_ctrl = 800, n_case = 200, p = P, K = 6, spar = g$spar, delta = 0.4,
               corr = g$corr, misspec = g$misspec, W0_months = W0_MONTHS)
    tag <- sprintf("p=%d corr=%s spar=%.1f misspec=%s", P, g$corr, g$spar, g$misspec)
    # Each finished cell is saved. A restart skips the cells that are done.
    # The file name holds the settings, so a run with other settings starts fresh.
    # The file is written under a temporary name first, so a stopped run
    # cannot leave a broken file.
    cell_file <- out_file(sprintf("factorial_cell_%s_R%s_spec%s_floor%s.rds",
                                  gsub("[^A-Za-z0-9]+", "_", tag),
                                  format(R_MC), format(SPEC), format(SENS_FLOOR)))
    if (file.exists(cell_file)) {
      arr <- readRDS(cell_file)
    } else {
      arr <- run_cell(R_MC, ga, MK, SPEC, ar1 = (g$misspec == "ar1"), use_slope = TRUE)
      tmp_file <- paste0(cell_file, ".tmp")
      saveRDS(arr, tmp_file)
      file.rename(tmp_file, cell_file)
    }

    long <- as.data.frame.table(arr, responseName = "value", stringsAsFactors = FALSE)
    per_cohort[[tag]] <- cbind(cell = tag, long)
    summary_rows[[tag]] <- cbind(cell = tag, summarize_runs(arr))
    pr <- do.call(rbind, lapply(seq_len(nrow(comparisons)), function(k) {
      cmp <- comparisons[k, ]
      ci <- paired_ci(arr[cmp$reference, cmp$metric, ] - arr[cmp$versus, cmp$metric, ])
      data.frame(cell = tag, cmp, diff = ci[["diff"]], lower = ci[["lower"]],
                 upper = ci[["upper"]], n = ci[["n"]], row.names = NULL)
    }))
    paired_rows[[tag]] <- pr

    m <- apply(arr, c(1, 2), mean, na.rm = TRUE)
    cat(sprintf("[%s] Sens: iPEB %.3f, best single %.3f, equal %.3f, PCA %.3f, logistic %.3f\n",
                tag, m["iPEB (sensitivity)", "Sens"], m["Best single marker (by sensitivity)", "Sens"],
                m["Equal weights", "Sens"], m["PCA-1", "Sens"], m["Logistic (current)", "Sens"]))
  }
}

per_cohort <- do.call(rbind, per_cohort)
smry <- do.call(rbind, summary_rows)
paired <- do.call(rbind, paired_rows)
utils::write.csv(per_cohort, out_file("factorial_per_cohort.csv"), row.names = FALSE)
utils::write.csv(smry, out_file("factorial_summary.csv"), row.names = FALSE)
utils::write.csv(paired, out_file("factorial_paired.csv"), row.names = FALSE)

## ---- Count the cells where iPEB is better or worse -------------------------
key <- unique(paired[, c("reference", "versus", "metric")])
counts <- do.call(rbind, lapply(seq_len(nrow(key)), function(k) {
  p <- paired[paired$reference == key$reference[k] & paired$versus == key$versus[k] &
                paired$metric == key$metric[k], ]
  data.frame(key[k, ], cells = nrow(p),
             better = sum(p$lower > 0, na.rm = TRUE),
             worse = sum(p$upper < 0, na.rm = TRUE),
             mean_diff = mean(p$diff, na.rm = TRUE), row.names = NULL)
}))
cat("\nNumber of cells where the 95% interval of the paired difference is above zero (better)\n")
cat("or below zero (worse). The difference is the reference method minus the other method.\n")
print(counts, row.names = FALSE)
utils::write.csv(counts, out_file("factorial_counts.csv"), row.names = FALSE)
write_session("factorial")

## ---- Mean sensitivity over all cells ---------------------------------------
sens_mean <- tapply(smry$mean[smry$metric == "Sens"], smry$method[smry$metric == "Sens"], mean)
cat("\nMean sensitivity over all cells\n")
print(round(sens_mean, 3))

# Check against the submitted paper. These four methods did not change.
old_file <- "reproduce_factorial_SensW_by_cell.csv"
if (file.exists(old_file)) {
  old <- utils::read.csv(old_file, row.names = 1, check.names = FALSE)
  map <- c(`Best single marker (by sensitivity)` = "Best-marginal PEB", `Equal weights` = "Equal-weights",
           `PCA-1` = "PCA-1", `iPEB (sensitivity)` = "iPEB")
  sens <- smry[smry$metric == "Sens", ]
  gap <- vapply(names(map), function(m) {
    now <- sens$mean[sens$method == m][match(rownames(old), sens$cell[sens$method == m])]
    max(abs(round(now, 4) - old[[map[[m]]]]))
  }, numeric(1))
  cat("\nCheck against the submitted paper: largest difference in mean sensitivity over the cells\n")
  print(gap)
  cat(if (all(gap < 1e-4)) "The numbers agree.\n" else "The numbers differ. Please check.\n")
  cat("(With fewer than 100 cohorts per cell, small differences are expected.)\n")
}

# Figure (see figures.R).
fig_factorial(smry)
cat("Wrote the factorial files to", OUT_DIR, "\n")
