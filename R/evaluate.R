#' Evaluate a fitted iPEB model
#'
#' Computes sensitivity, lead time and specificity at one or more operating
#' points. The thresholds are set on the training controls stored in the
#' fitted object and are applied unchanged to \code{newdata}. So all numbers
#' are out of sample when \code{newdata} holds new subjects.
#'
#' A case counts as detected if any visit before diagnosis is above the
#' threshold. With \code{level = "visit"} (default) the threshold is a quantile
#' of the training control visit scores, so \code{specificity} is per visit.
#' With \code{level = "subject"} the threshold is a quantile of the highest
#' score of each training control subject. In that case \code{specificity} is
#' the share of control subjects that are never flagged, which is the same unit
#' as sensitivity. Both realized specificities are always reported.
#'
#' @param object A fitted \code{"ipeb"} object.
#' @param ... Passed to methods.
#'
#' @return A data frame with one row per requested specificity and these
#'   columns:
#'   \describe{
#'     \item{specificity}{Target specificity at the chosen \code{level}.}
#'     \item{sensitivity}{Share of cases detected.}
#'     \item{lead_time}{Median lead time in years among detected cases.}
#'     \item{realized_specificity}{Per-visit specificity on \code{newdata}.}
#'     \item{auc}{Subject-level AUC. It does not depend on the threshold.}
#'     \item{subject_specificity}{Share of control subjects in \code{newdata}
#'       with no visit flagged.}
#'     \item{mean_lead_all}{Mean lead time in years over all cases. A case
#'       that is not detected counts as zero.}
#'     \item{early_1y, early_2y}{Share of all cases detected at least one or
#'       two years before diagnosis.}
#'   }
#'   \code{lead_time} uses detected cases only, so it describes a different
#'   set of cases for each model. \code{mean_lead_all}, \code{early_1y} and
#'   \code{early_2y} use all cases and can be compared directly across models.
#'
#' @examples
#' data(ipeb_example)
#' train <- subset(ipeb_example, split == "train")
#' test  <- subset(ipeb_example, split == "test")
#' \donttest{
#' fit <- ipeb(train, markers = c("m1", "m2", "m3"),
#'             innovation = "iid", slope = "off")
#' evaluate(fit, test, specificities = c(0.90, 0.95, 0.99))
#' evaluate(fit, test, specificities = 0.90, level = "subject")
#' }
#'
#' @export
evaluate <- function(object, ...) UseMethod("evaluate")

#' @param newdata A data frame with the same columns used for fitting. It must
#'   include the case indicator.
#' @param specificities Numeric vector of target specificities. The default is
#'   the specificity used for fitting.
#' @param window Optional detection window in months for the evaluation. The
#'   default \code{NULL} uses the window from fitting. Use \code{Inf} for all
#'   visits before diagnosis.
#' @param level Unit of the target specificity. \code{"visit"} (default) is
#'   per visit. \code{"subject"} is per subject over the whole follow-up.
#' @rdname evaluate
#' @method evaluate ipeb
#' @export
evaluate.ipeb <- function(object, newdata, specificities = NULL, window = NULL,
                          level = c("visit", "subject"), ...) {
  level <- match.arg(level)
  if (is.null(specificities)) specificities <- object$alpha
  if (!is.numeric(specificities) || any(specificities <= 0 | specificities >= 1))
    stop("`specificities` must be strictly between 0 and 1.", call. = FALSE)
  win <- if (is.null(window)) object$window else window
  if (!is.numeric(win) || win <= 0)
    stop("`window` must be a positive number of months (or Inf).", call. = FALSE)

  # Training control scores that set the threshold.
  ref <- if (level == "visit") object$train_ctrl_scores else object$train_ctrl_max
  if (is.null(ref))
    stop("This model was fitted with an older version of iPEB and does not ",
         "store per-subject control scores. Refit it to use level = \"subject\".",
         call. = FALSE)
  dat <- .prep_newdata(object, newdata, need_labels = TRUE)
  score <- .score_newdata(object, dat)
  auc <- .auc_subject(score, dat$D, dat$IDvar)
  rows <- lapply(specificities, function(s) {
    mt <- .metrics(score, dat$D, dat$IDvar, dat[[object$ttd_col]], ref, s, win)
    data.frame(specificity = s, sensitivity = unname(mt["SensW"]),
               lead_time = unname(mt["LT"]),
               realized_specificity = unname(mt["Spec"]), auc = auc,
               subject_specificity = unname(mt["SpecSubj"]),
               mean_lead_all = unname(mt["ELT"]),
               early_1y = unname(mt["Early1"]),
               early_2y = unname(mt["Early2"]))
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}
