# Functions for the lung analysis.
#
# Two scripts use this file.
#   reproduce_lung.R        runs the analysis on the synthetic cohort.
#   The real-data script    runs the same analysis on the PLCO data.
# Both scripts call run_lung_analysis() at the end of this file.
# The only difference is the PEB code for the fixed panels. The synthetic
# run uses the iPEB package. The real-data run uses the original PEB code.
#
# Source sim_helpers.R before this file. It provides the metrics and the
# output folder.
#
# The analysis is described by a list called `cfg`.
#   id, case, time, ttd, center   column names
#   markers4, markers6            marker column names (four and six markers)
#   covariates                    covariate column names for iPEB
#   panel4                        column with a published four-marker score,
#                                 or NULL to fit a logistic panel instead
#   alpha                         specificity at which iPEB is fitted
#   specs                         specificities that are reported
#   sens_floor                    sensitivity floor of the lead-time objective
#   seed                          seed for the iPEB fits and the bootstrap
#   n_boot                        number of bootstrap samples
#
# Methods compared.
#   ST panel-4                 fixed four-marker panel, one threshold for all
#   ST logistic-6              logistic regression on six markers, one threshold
#   ST logistic-6 + change     also uses the change since the previous draw
#   PEB panel-4                fixed four-marker panel through PEB
#   PEB logistic-6             fixed six-marker logistic panel through PEB
#   PEB selected-4             four markers picked by the logistic model, through PEB
#   iPEB-4, iPEB-6             iPEB on four or six markers
#   iPEB selected-4            iPEB that selects four of the six markers
# Each iPEB model is fitted once per objective (sensitivity and lead time).
# "ST" means a single threshold with no use of the subject's history.
# All logistic regressions use stats::glm with its default settings.

## ---- Scores of all methods --------------------------------------------------

# PEB score of one fixed panel, computed with the iPEB package.
# Classic PEB is the layer with a random intercept and independent residuals.
# `value` is the panel score of every row of `d`.
peb_package <- function(d, value, train_ids, cfg) {
  x <- d
  x$.panel <- value
  ipeb_innovations(x, ".panel", reference_ids = train_ids, id = cfg$id, case = cfg$case,
                   time = cfg$time, slope = "off", innovation = "iid")[, 1]
}

# Change of each marker since the subject's previous draw.
# The change is zero at the first draw. Returns `d` with extra columns.
add_changes <- function(d, cfg) {
  o <- order(d[[cfg$id]], d[[cfg$time]])
  for (m in cfg$markers6) {
    chg <- numeric(nrow(d))
    chg[o] <- ave(d[[m]][o], d[[cfg$id]][o], FUN = function(z) c(0, diff(z)))
    d[[paste0("chg_", m)]] <- chg
  }
  d
}

# Number of rows that have a factor covariate level not seen in training.
# iPEB leaves the markers of these rows unadjusted.
unseen_level_rows <- function(d, tr, cfg) {
  bad <- rep(FALSE, nrow(d))
  ctrl <- tr & d[[cfg$case]] == 0
  for (v in cfg$covariates) {
    if (is.factor(d[[v]]) || is.character(d[[v]])) {
      bad <- bad | !(as.character(d[[v]]) %in% unique(as.character(d[[v]][ctrl])))
    }
  }
  sum(bad)
}

# Fit every method on the training subjects and score every row of `d`.
# `peb_fun(d, value, train_ids, cfg)` returns the PEB score of a fixed panel.
# Returns a list.
#   scores  one score vector per method
#   info    a data frame with the variant, markers and weights of each iPEB fit
lung_fit_arms <- function(d, train_ids, cfg, peb_fun = peb_package) {
  tr <- d[[cfg$id]] %in% train_ids
  logit <- function(vars, data) {
    suppressWarnings(stats::glm(stats::reformulate(vars, response = cfg$case),
                                family = binomial, data = data))
  }
  lp <- function(g, data) suppressWarnings(as.numeric(stats::predict(g, newdata = data)))

  # Fixed four-marker panel: the published score if there is one.
  if (!is.null(cfg$panel4)) {
    panel4 <- d[[cfg$panel4]]
  } else {
    panel4 <- lp(logit(cfg$markers4, d[tr, ]), d)
  }

  # Fixed six-marker logistic panel, fitted on the training draws.
  g6 <- logit(cfg$markers6, d[tr, ])
  panel6 <- lp(g6, d)

  # Four markers with the largest absolute z value in the six-marker model.
  z <- summary(g6)$coefficients[-1, "z value"]
  sel4 <- names(sort(abs(z), decreasing = TRUE))[1:4]
  panel_sel4 <- lp(logit(sel4, d[tr, ]), d)

  # Logistic regression on the six markers and their changes.
  dc <- add_changes(d, cfg)
  change6 <- lp(logit(c(cfg$markers6, paste0("chg_", cfg$markers6)), dc[tr, ]), dc)

  # iPEB fits.
  info <- list()
  fit_ipeb <- function(label, markers, objective, select = "none", n_markers = NULL) {
    fit <- ipeb(d[tr, ], markers = markers, id = cfg$id, case = cfg$case, time = cfg$time,
                time_to_dx = cfg$ttd, covariates = cfg$covariates, objective = objective,
                alpha = cfg$alpha, slope = "off", innovation = "ar1", select = select,
                n_markers = n_markers, seed = cfg$seed, sens_floor = cfg$sens_floor)
    info[[label]] <<- data.frame(
      method = label, variant = fit$variant,
      markers = paste(fit$markers, collapse = " + "),
      weights = paste(sprintf("%.3f", fit$weights), collapse = ", "))
    predict(fit, d)
  }

  scores <- list(
    `ST panel-4` = panel4,
    `ST logistic-6` = panel6,
    `ST logistic-6 + change` = change6,
    `PEB panel-4` = peb_fun(d, panel4, train_ids, cfg),
    `PEB logistic-6` = peb_fun(d, panel6, train_ids, cfg),
    `PEB selected-4` = peb_fun(d, panel_sel4, train_ids, cfg))
  for (obj in c("sensitivity", "leadtime")) {
    tag <- if (obj == "sensitivity") "(sensitivity)" else "(lead time)"
    scores[[paste("iPEB-4", tag)]] <- fit_ipeb(paste("iPEB-4", tag), cfg$markers4, obj)
    scores[[paste("iPEB-6", tag)]] <- fit_ipeb(paste("iPEB-6", tag), cfg$markers6, obj)
    scores[[paste("iPEB selected-4", tag)]] <-
      fit_ipeb(paste("iPEB selected-4", tag), cfg$markers6, obj, select = "backward", n_markers = 4)
  }

  info <- do.call(rbind, info)
  info <- rbind(info, data.frame(method = "PEB selected-4", variant = "fixed logistic panel",
                                 markers = paste(sel4, collapse = " + "), weights = ""))
  rownames(info) <- NULL
  list(scores = scores, info = info)
}

# Pairs of methods that are compared. The first method is the reference.
lung_pairs <- function() {
  data.frame(
    reference = c("iPEB-4 (sensitivity)", "iPEB-6 (sensitivity)", "iPEB selected-4 (sensitivity)",
                  "iPEB-4 (sensitivity)",
                  "iPEB-6 (sensitivity)", "iPEB-6 (sensitivity)", "iPEB-6 (sensitivity)",
                  "iPEB-4 (lead time)", "iPEB-6 (lead time)", "iPEB selected-4 (lead time)",
                  "iPEB-4 (lead time)", "iPEB-6 (lead time)", "iPEB selected-4 (lead time)"),
    versus = c("PEB panel-4", "PEB logistic-6", "PEB selected-4",
               "ST panel-4",
               "ST panel-4", "ST logistic-6", "ST logistic-6 + change",
               "PEB panel-4", "PEB logistic-6", "PEB selected-4",
               "iPEB-4 (sensitivity)", "iPEB-6 (sensitivity)", "iPEB selected-4 (sensitivity)"),
    stringsAsFactors = FALSE)
}

## ---- Detection tables --------------------------------------------------------

# Detection results of every method at every specificity.
#   eval_rows   rows that are evaluated
#   calib_rows  training control rows that set the thresholds
#   level       "visit" sets per-visit specificity.
#               "subject" sets per-subject specificity.
# Returns a list.
#   lead    one matrix per specificity: cases in rows, methods in columns.
#           Each entry is the lead time in days. Zero means not detected.
#   nflag   one matrix per specificity: controls in rows, methods in columns.
#           Each entry is the number of flagged draws.
#   nvis    number of draws of each control
detection_tables <- function(scores, d, eval_rows, calib_rows, cfg, level = "visit") {
  ids <- as.character(d[[cfg$id]])
  case <- d[[cfg$case]]
  ttd <- d[[cfg$ttd]]
  ev_ctrl <- eval_rows & case == 0
  case_ids <- unique(ids[eval_rows & case == 1])
  ctrl_ids <- unique(ids[ev_ctrl])
  methods <- names(scores)

  lead <- list()
  nflag <- list()
  for (sp in cfg$specs) {
    L <- matrix(NA_real_, length(case_ids), length(methods), dimnames = list(case_ids, methods))
    Fl <- matrix(NA_real_, length(ctrl_ids), length(methods), dimnames = list(ctrl_ids, methods))
    for (a in methods) {
      s <- scores[[a]]
      cal <- s[calib_rows]
      if (level == "subject") cal <- tapply(cal, ids[calib_rows], max, na.rm = TRUE)
      thr <- quantile(cal, sp, na.rm = TRUE, type = 8)
      if (length(case_ids)) {
        ld <- case_leads(s[eval_rows], case[eval_rows], ids[eval_rows], ttd[eval_rows], thr)
        L[, a] <- ld[case_ids]
      }
      if (length(ctrl_ids)) {
        flag <- s[ev_ctrl] > thr
        flag[is.na(flag)] <- FALSE
        Fl[, a] <- tapply(flag, ids[ev_ctrl], sum)[ctrl_ids]
      }
    }
    lead[[as.character(sp)]] <- L
    nflag[[as.character(sp)]] <- Fl
  }
  nvis <- as.numeric(table(ids[ev_ctrl])[ctrl_ids])
  list(lead = lead, nflag = nflag, nvis = nvis)
}

# Join the detection tables of several folds into one table.
bind_tables <- function(tabs) {
  specs <- names(tabs[[1]]$lead)
  out <- list(lead = list(), nflag = list(), nvis = unlist(lapply(tabs, `[[`, "nvis")))
  for (sp in specs) {
    out$lead[[sp]] <- do.call(rbind, lapply(tabs, function(t) t$lead[[sp]]))
    out$nflag[[sp]] <- do.call(rbind, lapply(tabs, function(t) t$nflag[[sp]]))
  }
  out
}

# Metrics of every method from one lead matrix and one flag matrix.
# Returns a matrix with metrics in rows and methods in columns.
table_stats <- function(L, Fl, nvis) {
  med <- apply(L, 2, function(z) if (any(z > 0)) stats::median(z[z > 0]) / 365.25 else 0)
  rbind(Sens = colMeans(L > 0),
        Lead = med,
        MeanLead = colMeans(L) / 365.25,
        Early1 = colMeans(L >= 365.25),
        Early2 = colMeans(L >= 730.5),
        SpecVisit = 1 - colSums(Fl) / sum(nvis),
        SpecSubj = colMeans(Fl == 0))
}

# Point estimates and bootstrap 95% intervals from detection tables.
# Subjects are resampled with replacement. Cases and controls are resampled
# separately. The fitted models and the thresholds are kept fixed.
# The same resamples are used for every method, so differences are paired.
# For leave-one-center-out, subjects are resampled from all centers together.
# Returns a list with two data frames.
#   metrics  one row per specificity, method and metric
#   paired   one row per specificity, pair of methods and metric.
#            It also has the paired detection counts and the exact
#            McNemar p-value for the difference in sensitivity.
summarize_tables <- function(tab, pairs, n_boot, seed) {
  set.seed(seed)
  n_case <- nrow(tab$lead[[1]])
  n_ctrl <- nrow(tab$nflag[[1]])
  IC <- matrix(sample.int(n_case, n_case * n_boot, replace = TRUE), n_boot, n_case)
  IK <- matrix(sample.int(n_ctrl, n_ctrl * n_boot, replace = TRUE), n_boot, n_ctrl)
  qs <- function(v) stats::quantile(v, c(0.025, 0.975), na.rm = TRUE, names = FALSE)

  metrics <- list()
  paired <- list()
  for (sp in names(tab$lead)) {
    L <- tab$lead[[sp]]
    Fl <- tab$nflag[[sp]]
    est <- table_stats(L, Fl, tab$nvis)
    boot <- array(NA_real_, c(n_boot, nrow(est), ncol(est)),
                  dimnames = list(NULL, rownames(est), colnames(est)))
    for (b in seq_len(n_boot)) {
      boot[b, , ] <- table_stats(L[IC[b, ], , drop = FALSE], Fl[IK[b, ], , drop = FALSE],
                                 tab$nvis[IK[b, ]])
    }

    for (meth in colnames(est)) {
      for (m in rownames(est)) {
        ci <- qs(boot[, m, meth])
        metrics[[length(metrics) + 1]] <- data.frame(
          specificity = as.numeric(sp), method = meth, metric = m,
          estimate = est[m, meth], lower = ci[1], upper = ci[2],
          n_cases = n_case, n_controls = n_ctrl)
      }
    }

    for (k in seq_len(nrow(pairs))) {
      a <- pairs$reference[k]
      b <- pairs$versus[k]
      det_a <- L[, a] > 0
      det_b <- L[, b] > 0
      only_a <- sum(det_a & !det_b)
      only_b <- sum(!det_a & det_b)
      p_mcnemar <- if (only_a + only_b > 0) {
        stats::binom.test(only_a, only_a + only_b, 0.5)$p.value
      } else {
        1
      }
      both <- det_a & det_b
      lead_diff_both <- if (any(both)) mean(L[both, a] - L[both, b]) / 365.25 else NA_real_
      for (m in rownames(est)) {
        ci <- qs(boot[, m, a] - boot[, m, b])
        paired[[length(paired) + 1]] <- data.frame(
          specificity = as.numeric(sp), reference = a, versus = b, metric = m,
          diff = est[m, a] - est[m, b], lower = ci[1], upper = ci[2],
          both = sum(both), reference_only = only_a, versus_only = only_b,
          neither = sum(!det_a & !det_b), mcnemar_p = p_mcnemar,
          lead_diff_both_years = lead_diff_both)
      }
    }
  }
  list(metrics = do.call(rbind, metrics), paired = do.call(rbind, paired))
}

## ---- Other tables --------------------------------------------------------------

# AUC of every method on the chosen rows.
#   AUC      the paper's AUC (per-visit false positives, per-subject detection).
#            It uses a grid of 0.01, as in the submitted lung tables.
#   AUCsubj  the subject-level AUC
auc_table <- function(scores, d, rows, cfg) {
  ids <- as.character(d[[cfg$id]])
  out <- lapply(names(scores), function(a) {
    s <- scores[[a]]
    data.frame(method = a,
               AUC = roc_auc(s[rows], d[[cfg$case]][rows], ids[rows], g = seq(0, 1, 0.01)),
               AUCsubj = auc_subject(s[rows], d[[cfg$case]][rows], ids[rows]))
  })
  do.call(rbind, out)
}

# Sensitivity by time before diagnosis.
# The windows are 0 to 1 year, 1 to 2 years, and more than 2 years.
# For each window, the cases with at least one draw in the window are used.
# A case is detected in a window if a draw in that window is above the threshold.
window_table <- function(scores, d, eval_rows, calib_rows, cfg) {
  ids <- as.character(d[[cfg$id]])
  case <- d[[cfg$case]]
  yrs <- d[[cfg$ttd]] / 365.25
  windows <- list(`0 to 1 year` = c(0, 1), `1 to 2 years` = c(1, 2), `over 2 years` = c(2, Inf))
  out <- list()
  for (sp in cfg$specs) {
    for (a in names(scores)) {
      s <- scores[[a]]
      thr <- quantile(s[calib_rows], sp, na.rm = TRUE, type = 8)
      for (w in names(windows)) {
        lim <- windows[[w]]
        rows <- which(eval_rows & case == 1 & yrs > lim[1] & yrs <= lim[2])
        if (length(rows)) {
          hit <- tapply(s[rows] > thr, ids[rows], function(z) any(z, na.rm = TRUE))
          n <- length(hit)
          sens <- mean(hit)
        } else {
          n <- 0
          sens <- NA_real_
        }
        out[[length(out) + 1]] <- data.frame(specificity = sp, method = a, window = w,
                                             n_cases = n, sensitivity = sens)
      }
    }
  }
  do.call(rbind, out)
}

## ---- Leave-one-center-out ------------------------------------------------------

# Hold out each center in turn. Fit every method on the other centers and
# score the held-out center. The thresholds come from the training controls
# of each fold. Returns the joined detection tables and the fit details.
lung_loco <- function(d, cfg, peb_fun = peb_package) {
  centers <- sort(unique(as.character(d[[cfg$center]])))
  folds <- par_lapply(centers, function(cn) {
    tryCatch({
      test_rows <- as.character(d[[cfg$center]]) == cn
      train_ids <- unique(d[[cfg$id]][!test_rows])
      arms <- lung_fit_arms(d, train_ids, cfg, peb_fun)
      calib <- !test_rows & d[[cfg$case]] == 0
      list(center = cn,
           visit = detection_tables(arms$scores, d, test_rows, calib, cfg, "visit"),
           subject = detection_tables(arms$scores, d, test_rows, calib, cfg, "subject"),
           info = cbind(center = cn, arms$info),
           unseen = unseen_level_rows(d, !test_rows, cfg))
    }, error = function(e) conditionMessage(e))
  })
  failed <- !vapply(folds, is.list, logical(1))
  if (any(failed)) {
    stop("Leave-one-center-out failed for center(s) ", paste(centers[failed], collapse = ", "),
         ": ", paste(unlist(folds[failed]), collapse = " | "))
  }
  list(visit = bind_tables(lapply(folds, `[[`, "visit")),
       subject = bind_tables(lapply(folds, `[[`, "subject")),
       info = do.call(rbind, lapply(folds, `[[`, "info")),
       by_center = folds)
}

## ---- Sensitivity floor curve ---------------------------------------------------

# Refit the lead-time objective for several sensitivity floors.
# A floor of 1 allows no loss of sensitivity. A floor of 0 has no constraint.
# Returns the test metrics for each floor, panel and specificity.
lung_floor_curve <- function(d, train_ids, eval_rows, cfg,
                             floors = c(1, 0.95, 0.90, 0.80, 0.70, 0.50, 0)) {
  tr <- d[[cfg$id]] %in% train_ids
  calib <- tr & d[[cfg$case]] == 0
  panels <- list(`4 markers` = cfg$markers4, `6 markers` = cfg$markers6)
  jobs <- expand.grid(panel = names(panels), floor = floors, stringsAsFactors = FALSE)
  res <- par_lapply(seq_len(nrow(jobs)), function(k) tryCatch({
    fit <- ipeb(d[tr, ], markers = panels[[jobs$panel[k]]], id = cfg$id, case = cfg$case,
                time = cfg$time, time_to_dx = cfg$ttd, covariates = cfg$covariates,
                objective = "leadtime", alpha = cfg$alpha, slope = "off", innovation = "ar1",
                seed = cfg$seed, sens_floor = jobs$floor[k])
    tab <- detection_tables(list(iPEB = predict(fit, d)), d, eval_rows, calib, cfg, "visit")
    rows <- lapply(names(tab$lead), function(sp) {
      st <- table_stats(tab$lead[[sp]], tab$nflag[[sp]], tab$nvis)
      data.frame(panel = jobs$panel[k], sens_floor = jobs$floor[k], specificity = as.numeric(sp),
                 t(st[, "iPEB"]), variant = fit$variant,
                 weights = paste(sprintf("%.3f", fit$weights), collapse = ", "))
    })
    do.call(rbind, rows)
  }, error = function(e) conditionMessage(e)))
  failed <- !vapply(res, is.data.frame, logical(1))
  if (any(failed)) {
    stop("The floor curve failed: ", paste(unique(unlist(res[failed])), collapse = " | "))
  }
  do.call(rbind, res)
}

## ---- The whole analysis --------------------------------------------------------

# Run the full lung analysis and write the result files.
#   d          the data, one row per draw
#   train_ids  training subjects of the fixed center split
#   cfg        the settings (see the top of this file)
#   peb_fun    function that gives the PEB score of a fixed panel
#   prefix     start of every output file name
#
# Output files (in the results folder).
#   <prefix>_fit_details.csv        variant, markers and weights of each iPEB fit
#   <prefix>_scores.csv             score of every method for every draw
#   <prefix>_test_metrics.csv       test centers: estimates and 95% intervals
#   <prefix>_test_paired.csv        test centers: paired differences
#   <prefix>_train_metrics.csv      training centers: the same metrics
#   <prefix>_train_paired.csv       training centers: paired differences
#   <prefix>_test_subject_*.csv     test centers with per-subject thresholds
#   <prefix>_auc.csv                AUC on the test and training centers
#   <prefix>_windows.csv            sensitivity by time before diagnosis
#   <prefix>_loco_*.csv             leave-one-center-out results
#   <prefix>_floor_curve.csv        sensitivity floor curve
#   <prefix>_session.txt            R and package versions
run_lung_analysis <- function(d, train_ids, cfg, peb_fun = peb_package, prefix = "lung") {
  save_csv <- function(x, name) {
    utils::write.csv(x, out_file(paste0(prefix, "_", name, ".csv")), row.names = FALSE)
  }
  pairs <- lung_pairs()
  tr <- d[[cfg$id]] %in% train_ids
  te <- !tr
  calib <- tr & d[[cfg$case]] == 0
  n_unseen <- unseen_level_rows(d, tr, cfg)
  if (n_unseen > 0) {
    cat("Note:", n_unseen, "draws have a covariate level that is not in the training controls.\n")
  }

  cat("Part 1 of 3: fixed center split\n")
  arms <- lung_fit_arms(d, train_ids, cfg, peb_fun)
  save_csv(arms$info, "fit_details")
  save_csv(data.frame(id = d[[cfg$id]], case = d[[cfg$case]], time_to_dx = d[[cfg$ttd]],
                      split = ifelse(tr, "train", "test"), do.call(cbind, arms$scores),
                      check.names = FALSE), "scores")

  test_visit <- summarize_tables(detection_tables(arms$scores, d, te, calib, cfg, "visit"),
                                 pairs, cfg$n_boot, cfg$seed)
  save_csv(test_visit$metrics, "test_metrics")
  save_csv(test_visit$paired, "test_paired")

  train_visit <- summarize_tables(detection_tables(arms$scores, d, tr, calib, cfg, "visit"),
                                  pairs, cfg$n_boot, cfg$seed)
  save_csv(train_visit$metrics, "train_metrics")
  save_csv(train_visit$paired, "train_paired")

  test_subject <- summarize_tables(detection_tables(arms$scores, d, te, calib, cfg, "subject"),
                                   pairs, cfg$n_boot, cfg$seed)
  save_csv(test_subject$metrics, "test_subject_metrics")
  save_csv(test_subject$paired, "test_subject_paired")

  auc <- rbind(cbind(split = "test", auc_table(arms$scores, d, te, cfg)),
               cbind(split = "train", auc_table(arms$scores, d, tr, cfg)))
  save_csv(auc, "auc")
  save_csv(window_table(arms$scores, d, te, calib, cfg), "windows")

  cat("Part 2 of 3: leave-one-center-out\n")
  loco <- lung_loco(d, cfg, peb_fun)
  loco_visit <- summarize_tables(loco$visit, pairs, cfg$n_boot, cfg$seed)
  loco_subject <- summarize_tables(loco$subject, pairs, cfg$n_boot, cfg$seed)
  save_csv(loco_visit$metrics, "loco_metrics")
  save_csv(loco_visit$paired, "loco_paired")
  save_csv(loco_subject$metrics, "loco_subject_metrics")
  save_csv(loco_subject$paired, "loco_subject_paired")
  save_csv(loco$info, "loco_fit_details")

  # Sensitivity of every method in each held-out center.
  by_center <- do.call(rbind, lapply(loco$by_center, function(f) {
    do.call(rbind, lapply(names(f$visit$lead), function(sp) {
      L <- f$visit$lead[[sp]]
      data.frame(center = f$center, specificity = as.numeric(sp), method = colnames(L),
                 n_cases = nrow(L), n_controls = length(f$visit$nvis),
                 sensitivity = if (nrow(L)) colMeans(L > 0) else NA_real_,
                 draws_with_unseen_level = f$unseen, row.names = NULL)
    }))
  }))
  save_csv(by_center, "loco_by_center")

  cat("Part 3 of 3: sensitivity floor curve\n")
  save_csv(lung_floor_curve(d, train_ids, te, cfg), "floor_curve")

  # Print the main results.
  show <- function(x, metric_names) {
    x <- x[x$metric %in% metric_names, ]
    x$text <- sprintf("%.3f (%.3f to %.3f)", x$estimate, x$lower, x$upper)
    wide <- stats::reshape(x[, c("specificity", "method", "metric", "text")],
                           idvar = c("specificity", "method"), timevar = "metric",
                           direction = "wide")
    names(wide) <- sub("^text\\.", "", names(wide))
    print(wide, row.names = FALSE)
  }
  cat("\nTest centers: estimate (95% interval)\n")
  show(test_visit$metrics, c("Sens", "MeanLead", "Early1", "SpecVisit", "SpecSubj"))
  cat("\nLeave-one-center-out: estimate (95% interval)\n")
  show(loco_visit$metrics, c("Sens", "MeanLead", "Early1", "SpecVisit", "SpecSubj"))
  cat("\nTest centers: sensitivity difference, reference minus other method\n")
  p <- test_visit$paired[test_visit$paired$metric == "Sens", ]
  p$text <- sprintf("%+.3f (%+.3f to %+.3f)", p$diff, p$lower, p$upper)
  print(p[, c("specificity", "reference", "versus", "text", "reference_only", "versus_only",
              "mcnemar_p")], row.names = FALSE)

  write_session(prefix)
  cat("\nWrote the", prefix, "files to", OUT_DIR, "\n")
  invisible(list(arms = arms, test = test_visit, train = train_visit, loco = loco))
}
