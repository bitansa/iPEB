#' Fit and evaluate iPEB in one call
#'
#' Fits \code{\link{ipeb}} on \code{train} and evaluates the fitted model on
#' \code{test}.
#'
#' @inheritParams ipeb
#' @param train Training data frame.
#' @param test Test data frame with the same columns as \code{train}.
#' @param specificities Numeric vector of target specificities for the
#'   evaluation. The default is \code{alpha}.
#' @param eval_window Optional detection window in months for the evaluation.
#'   The default \code{NULL} uses the training window.
#' @param level Unit of the target specificity in the evaluation,
#'   \code{"visit"} (default) or \code{"subject"}. See \code{\link{evaluate}}.
#'
#' @return A list with two elements. \code{fit} is the fitted \code{"ipeb"}
#'   object. \code{evaluation} is the data frame returned by
#'   \code{\link{evaluate}} on \code{test}.
#'
#' @examples
#' data(ipeb_example)
#' train <- subset(ipeb_example, split == "train")
#' test  <- subset(ipeb_example, split == "test")
#' \donttest{
#' res <- ipeb_run(train, test, markers = c("m1", "m2", "m3"),
#'                 objective = "sensitivity", innovation = "iid", slope = "off",
#'                 specificities = c(0.90, 0.95, 0.99))
#' res$evaluation
#' }
#'
#' @seealso \code{\link{ipeb}}, \code{\link{evaluate}}
#' @export
ipeb_run <- function(train, test, markers, id = "id", case = "case",
                     time = "time", time_to_dx = "time_to_dx",
                     covariates = character(0),
                     objective = c("sensitivity", "leadtime"),
                     alpha = 0.95, window = Inf,
                     slope = c("auto", "on", "off"),
                     innovation = c("auto", "ar1", "iid"),
                     select = c("none", "backward"),
                     n_markers = NULL, validation_frac = 0.25,
                     specificities = NULL, eval_window = NULL, seed = NULL,
                     sens_floor = 0.90, level = c("visit", "subject")) {
  level <- match.arg(level)
  fit <- ipeb(train, markers = markers, id = id, case = case, time = time,
              time_to_dx = time_to_dx, covariates = covariates,
              objective = objective, alpha = alpha, window = window,
              sens_floor = sens_floor,
              slope = slope, innovation = innovation, select = select,
              n_markers = n_markers, validation_frac = validation_frac, seed = seed)
  ev <- evaluate(fit, test, specificities = specificities, window = eval_window,
                 level = level)
  list(fit = fit, evaluation = ev)
}
