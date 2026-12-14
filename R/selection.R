# Feature selection. Internal.
#
# Each marker subset is scored on a validation part of the training data.
# The subset is fitted with the scalar variant on the other part.
#   Sensitivity objective: the score is the validation sensitivity.
#   Lead-time objective: the score is the validation mean lead time.
#     A subset whose sensitivity is below the floor is ranked last.
#     The floor is `sens_floor` times the validation sensitivity of the
#     full panel under the sensitivity objective.
#
# `direction` can be "forward", "backward" or "best".
#   forward   Start empty and add one marker at a time.
#   backward  Start with all markers and drop one at a time.
#   best      Try every subset. Only for small panels.
.select_markers <- function(dat, train_ids, marker_cols, objective, cov_cols,
                            alpha, window, use_slope, ar1, time_col, ttd_col,
                            val_frac, sens_floor = 0.90, direction, tol = 0,
                            max_keep = Inf) {
  if (length(marker_cols) < 2L) return(marker_cols)

  # Split the training subjects into a fitting part and a validation part.
  isc <- tapply(dat$D, dat$IDvar, max)
  trc <- intersect(train_ids, names(isc)[isc == 1])
  trk <- intersect(train_ids, names(isc)[isc == 0])
  f <- c(sample(trc, round((1 - val_frac) * length(trc))),
         sample(trk, round((1 - val_frac) * length(trk))))
  iv <- dat$IDvar %in% setdiff(train_ids, f)

  # Fit a subset on the fitting part and score it on the validation part.
  val_metrics <- function(cols, obj) {
    s <- tryCatch(.fit_layer_and_combiner(dat, fit_ids = f, tune_ids = f,
            marker_cols = cols, variant = "scalar", objective = obj,
            cov_cols = cov_cols, alpha = alpha, window = window,
            use_slope = use_slope, ar1 = ar1, time_col = time_col,
            ttd_col = ttd_col, sens_floor = sens_floor)$score,
          error = function(e) NULL)
    if (is.null(s)) return(NULL)
    .metrics(s[iv], dat$D[iv], dat$IDvar[iv], dat[[ttd_col]][iv],
             s[iv & dat$D == 0], alpha, window)
  }

  # Sensitivity floor for the lead-time objective.
  floor_val <- 0
  if (objective == "leadtime") {
    ref <- val_metrics(marker_cols, "sens")
    if (!is.null(ref) && is.finite(ref["SensW"])) {
      floor_val <- sens_floor * unname(ref["SensW"])
    }
  }

  # Score of a subset. A larger value is better.
  val_obj <- function(cols) {
    if (length(cols) == 0L) return(-Inf)
    mt <- val_metrics(cols, objective)
    if (is.null(mt)) return(-Inf)
    v <- .objective_value(mt, objective)
    # A subset below the floor ranks under every subset above the floor.
    # Among subsets below the floor, higher sensitivity ranks higher.
    if (objective == "leadtime" && is.finite(mt["SensW"]) &&
        unname(mt["SensW"]) < floor_val - 1e-9) {
      v <- -1e3 + unname(mt["SensW"])
    }
    if (is.finite(v)) v else -Inf
  }

  forward <- function() {
    chosen <- character(0); pool <- marker_cols; best <- -Inf
    while (length(pool) > 0L) {
      sc <- vapply(pool, function(m) val_obj(c(chosen, m)), numeric(1))
      j <- which.max(sc)
      if (sc[j] > best + tol) {
        chosen <- c(chosen, pool[j]); pool <- pool[-j]; best <- sc[j]
      } else break
    }
    if (length(chosen) == 0L) marker_cols else chosen
  }
  backward <- function() {
    chosen <- marker_cols; best <- val_obj(chosen)
    while (length(chosen) > 1L) {
      sc <- vapply(seq_along(chosen), function(k) val_obj(chosen[-k]), numeric(1))
      j <- which.max(sc)
      if (length(chosen) > max_keep) { chosen <- chosen[-j]; best <- sc[j] }
      else if (is.infinite(max_keep) && sc[j] >= best - tol) { chosen <- chosen[-j]; best <- sc[j] }
      else break
    }
    chosen
  }
  bestsub <- function() {
    ns <- length(marker_cols)
    if (2^ns - 1 > 1023) {
      warning("Too many markers for best-subset (more than 10). Using forward selection.")
      return(forward())
    }
    subs <- unlist(lapply(seq_len(ns), function(k) utils::combn(marker_cols, k, simplify = FALSE)),
                   recursive = FALSE)
    sc <- vapply(subs, val_obj, numeric(1))
    subs[[which.max(sc)]]
  }
  switch(direction, forward = forward(), backward = backward(), best = bestsub())
}
