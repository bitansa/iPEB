# Check the input data and copy the user columns to the internal names.
.standardize_data <- function(data, id, case, time, time_to_dx, markers, covariates) {
  if (!is.data.frame(data)) stop("`data` must be a data.frame.", call. = FALSE)
  req <- c(id, case, time, time_to_dx, markers, covariates)
  miss <- setdiff(req, names(data))
  if (length(miss)) stop("Columns not found in `data`: ", paste(miss, collapse = ", "), call. = FALSE)
  if (length(markers) < 1L) stop("At least one marker column is required.", call. = FALSE)
  d <- as.data.frame(data)
  d$IDvar <- d[[id]]
  cs <- d[[case]]
  if (is.logical(cs)) cs <- as.integer(cs)
  if (!all(stats::na.omit(cs) %in% c(0, 1))) stop("`case` column must be 0/1 (or logical).", call. = FALSE)
  d$D <- as.integer(cs)
  d[[time]] <- as.numeric(d[[time]])
  d[[time_to_dx]] <- as.numeric(d[[time_to_dx]])
  for (m in markers) d[[m]] <- as.numeric(d[[m]])
  d
}

# Stop with a clear message if the old "combined" objective is requested.
# It was the old lead-time objective with a smaller weight on lead time.
.check_objective <- function(objective) {
  if (is.character(objective) && length(objective) == 1L &&
      identical(objective, "combined"))
    stop("The \"combined\" objective was removed after iPEB 0.1.1. Use ",
         "objective = \"leadtime\", which maximizes detection lead time ",
         "subject to a sensitivity floor (see `sens_floor`).", call. = FALSE)
  invisible(TRUE)
}

#' Fit an improved Parametric Empirical Bayes (iPEB) model
#'
#' Fits the iPEB model on longitudinal biomarker data. The model standardizes
#' each visit against the subject's own history, taking the time between
#' visits into account. It then combines the markers into one score with
#' weights chosen for a clinical objective. Covariate adjustment and feature
#' selection are optional. The fitted object can score and evaluate new
#' subjects with \code{\link{predict.ipeb}} and \code{\link{evaluate}}.
#'
#' @param data A long-format data frame with one row per subject-visit.
#' @param markers Character vector of biomarker column names.
#' @param id,case,time,time_to_dx Column names for the subject identifier, the
#'   case indicator (1 = case, 0 = control), the visit time, and the number of
#'   days from the visit to diagnosis. The last one is used for lead time.
#' @param covariates Character vector of covariate column names to adjust for.
#'   The default is no covariates.
#' @param objective Clinical objective. \code{"sensitivity"} (default) detects
#'   as many cases as possible at the chosen specificity. It uses closed-form
#'   weights. \code{"leadtime"} detects cases as early as possible. It
#'   maximizes the mean lead time over all cases, where a case that is not
#'   detected counts as zero. Sensitivity must stay at or above
#'   \code{sens_floor} times the sensitivity of the closed-form weights on the
#'   training data.
#' @param alpha Per-visit specificity at which the weights are optimized. The
#'   default is \code{0.95}.
#' @param window Optional detection window in months. Only visits inside this
#'   window before diagnosis count as detections. The default, \code{Inf}, uses
#'   all visits before diagnosis. The window is used in the lead-time search,
#'   in the choice of variant and in marker selection. The closed-form weights
#'   of the sensitivity objective do not depend on it. \code{evaluate()} can
#'   use a different window.
#' @param slope Random slope in the layer. \code{"auto"} (default) turns it on
#'   when the median number of visits per subject is at least five.
#'   \code{"on"} and \code{"off"} force the choice.
#' @param innovation Residual model. \code{"auto"} (default) and \code{"ar1"}
#'   use residuals that are correlated over time (AR(1)/OU), with weaker
#'   correlation for longer gaps. \code{"iid"} uses independent residuals.
#' @param select Feature selection. \code{"none"} (default) keeps all markers.
#'   \code{"backward"} drops markers one at a time, guided by the objective.
#' @param n_markers Optional number of markers to keep when \code{select} is
#'   not \code{"none"}.
#' @param validation_frac Fraction of training subjects held out as a
#'   validation part. It is used to select markers and to choose between the
#'   scalar and the multivariate variant. The variant with the better
#'   validation value of the objective is kept. Under the lead-time objective
#'   a variant must also keep \code{sens_floor} times the higher validation
#'   sensitivity of the two variants. The default is \code{0.25}.
#' @param seed Optional single number. \code{ipeb()} draws a random validation
#'   split, so two calls on the same data can give slightly different weights.
#'   A \code{seed} makes the fit reproducible. The default \code{NULL} does not
#'   set a seed.
#' @param sens_floor Used only when \code{objective = "leadtime"}. It is the
#'   fraction of the sensitivity-objective sensitivity that the lead-time
#'   weights must keep on the training data. The default is \code{0.90}. A
#'   value of \code{1} allows no loss of sensitivity. A value of \code{0}
#'   removes the constraint. The constraint holds on the training data and is
#'   not guaranteed on new data. The same fraction is used on the validation
#'   part when markers are selected and when the variant is chosen.
#'
#' @return An object of class \code{"ipeb"}. It is a list with the fitted
#'   weights, the selected markers, the chosen variant, the layer parameters,
#'   and the training control scores that set the thresholds.
#'
#' @examples
#' data(ipeb_example)
#' train <- subset(ipeb_example, split == "train")
#' \donttest{
#' fit <- ipeb(train, markers = c("m1", "m2", "m3"),
#'             id = "id", case = "case", time = "time",
#'             time_to_dx = "time_to_dx", objective = "sensitivity",
#'             innovation = "iid", slope = "off")
#' fit
#' }
#'
#' @seealso \code{\link{predict.ipeb}}, \code{\link{evaluate}}, \code{\link{ipeb_run}}
#' @export
ipeb <- function(data, markers, id = "id", case = "case", time = "time",
                 time_to_dx = "time_to_dx", covariates = character(0),
                 objective = c("sensitivity", "leadtime"),
                 alpha = 0.95, window = Inf,
                 slope = c("auto", "on", "off"),
                 innovation = c("auto", "ar1", "iid"),
                 select = c("none", "backward"),
                 n_markers = NULL, validation_frac = 0.25, seed = NULL,
                 sens_floor = 0.90) {
  .check_objective(objective)
  objective <- match.arg(objective)
  slope <- match.arg(slope)
  innovation <- match.arg(innovation)
  select <- match.arg(select)
  obj_internal <- if (objective == "sensitivity") "sens" else objective
  if (!is.numeric(alpha) || alpha <= 0 || alpha >= 1)
    stop("`alpha` must be strictly between 0 and 1.", call. = FALSE)
  if (!is.numeric(sens_floor) || length(sens_floor) != 1L || is.na(sens_floor) ||
      sens_floor < 0 || sens_floor > 1)
    stop("`sens_floor` must be a single number between 0 and 1.", call. = FALSE)
  if (!is.numeric(window) || length(window) != 1L || is.na(window) || window <= 0)
    stop("`window` must be a positive number of months (or Inf).", call. = FALSE)
  if (!is.null(n_markers) && (!is.numeric(n_markers) || length(n_markers) != 1L ||
                              is.na(n_markers) || n_markers < 1))
    stop("`n_markers` must be a single number of at least 1, or NULL.", call. = FALSE)
  if (!is.numeric(validation_frac) || length(validation_frac) != 1L ||
      is.na(validation_frac) || validation_frac <= 0 || validation_frac >= 1)
    stop("`validation_frac` must be strictly between 0 and 1.", call. = FALSE)

  # The fit draws a random validation split of the training subjects.
  # A `seed` makes the fit reproducible.
  if (!is.null(seed)) {
    if (!is.numeric(seed) || length(seed) != 1L)
      stop("`seed` must be a single number or NULL.", call. = FALSE)
    set.seed(seed)
  }

  dat <- .standardize_data(data, id, case, time, time_to_dx, markers, covariates)
  time_col <- time
  ttd_col <- time_to_dx
  train_ids <- unique(dat$IDvar)

  visits <- as.numeric(table(dat$IDvar))
  use_slope <- switch(slope, on = TRUE, off = FALSE,
                      auto = stats::median(visits) >= 5)
  ar1 <- switch(innovation, ar1 = TRUE, iid = FALSE, auto = TRUE)
  max_keep <- if (is.null(n_markers)) Inf else n_markers

  # Optional feature selection.
  marker_cols <- markers
  if (select != "none") {
    marker_cols <- .select_markers(dat, train_ids, marker_cols, obj_internal,
      covariates, alpha, window, use_slope, ar1, time_col, ttd_col,
      validation_frac, sens_floor = sens_floor, direction = select,
      max_keep = max_keep)
  }

  # Choose the scalar or the multivariate variant.
  # Fit both on one part of the training data and score the validation part.
  #   Sensitivity objective: keep the variant with higher sensitivity.
  #   Lead-time objective: keep the variant with the longer mean lead time,
  #   among variants that keep `sens_floor` of the best sensitivity.
  isc <- tapply(dat$D, dat$IDvar, max)
  trc <- intersect(train_ids, names(isc)[isc == 1])
  trk <- intersect(train_ids, names(isc)[isc == 0])
  f <- c(sample(trc, round((1 - validation_frac) * length(trc))),
         sample(trk, round((1 - validation_frac) * length(trk))))
  iv <- dat$IDvar %in% setdiff(train_ids, f)
  variants <- if (length(marker_cols) >= 2L) c("scalar", "mv") else "scalar"
  vmet <- sapply(variants, function(v) {
    s <- .fit_layer_and_combiner(dat, fit_ids = f, tune_ids = f,
           marker_cols = marker_cols, variant = v, objective = obj_internal,
           cov_cols = covariates, alpha = alpha, window = window,
           use_slope = use_slope, ar1 = ar1, time_col = time_col,
           ttd_col = ttd_col, sens_floor = sens_floor)$score
    .metrics(s[iv], dat$D[iv], dat$IDvar[iv], dat[[ttd_col]][iv],
             s[iv & dat$D == 0], alpha, window)[c("SensW", "ELT")]
  })
  best <- variants[which.max(vmet["SensW", ])]
  if (obj_internal == "leadtime") {
    ok <- which(vmet["SensW", ] >= sens_floor * max(vmet["SensW", ]) - 1e-9 &
                  is.finite(vmet["ELT", ]))
    if (length(ok)) best <- variants[ok[which.max(vmet["ELT", ok])]]
  }

  # Refit the chosen variant on all training subjects.
  fit <- .fit_layer_and_combiner(dat, fit_ids = train_ids, tune_ids = train_ids,
    marker_cols = marker_cols, variant = best, objective = obj_internal,
    cov_cols = covariates, alpha = alpha, window = window,
    use_slope = use_slope, ar1 = ar1, time_col = time_col, ttd_col = ttd_col,
    sens_floor = sens_floor)

  # Keep the training control scores. They set the thresholds later.
  # `ctrl_max` has one value per control subject (the highest score).
  ctrl_rows <- dat$D == 0
  ctrl_ids <- dat$IDvar[ctrl_rows]
  ctrl_max <- as.numeric(tapply(fit$score[ctrl_rows],
                                match(ctrl_ids, unique(ctrl_ids)),
                                function(z) if (all(is.na(z))) NA_real_ else
                                  max(z, na.rm = TRUE)))

  structure(list(
    call = match.call(),
    objective = objective, objective_internal = obj_internal,
    alpha = alpha, window = window,
    sens_floor = if (objective == "leadtime") sens_floor else NA_real_,
    slope = use_slope, ar1 = ar1, select = select,
    variant = best, weights = stats::setNames(fit$w, marker_cols),
    markers = marker_cols, markers_input = markers, covariates = covariates,
    cov_models = fit$cov_models, uni_params = fit$uni_params,
    mv_params = fit$mv_params,
    id = id, case = case, time = time, time_to_dx = time_to_dx,
    time_col = time_col, ttd_col = ttd_col,
    train_ctrl_scores = fit$score[ctrl_rows],
    train_ctrl_max = ctrl_max[is.finite(ctrl_max)],
    n_train_subjects = length(train_ids),
    n_train_cases = sum(isc == 1), n_train_controls = sum(isc == 0)
  ), class = "ipeb")
}
