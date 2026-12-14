#' Time-gap-aware standardized innovations
#'
#' Returns the standardized innovations from the iPEB layer. For each marker,
#' a mixed model with a random intercept and an optional random slope is
#' fitted on the control visits of the reference subjects. Each visit is then
#' predicted from the subject's earlier visits. The innovation is the
#' prediction error divided by its standard deviation. With
#' \code{innovation = "ar1"} the prediction variance grows with the time since
#' the previous visit, so innovations are comparable across uneven schedules.
#'
#' This is the layer used inside \code{\link{ipeb}}. It is exported so that
#' other history-adjusted scores can be built from the same layer. Examples
#' are a PEB score for a fixed panel, a PEB score for a single marker, or a
#' principal component of the innovations.
#'
#' @param data A long-format data frame with one row per subject-visit.
#' @param markers Character vector of biomarker column names to standardize.
#' @param reference_ids Optional vector of subject ids. The control visits of
#'   these subjects are used to estimate the layer. The default is all
#'   subjects in \code{data}.
#' @param id,case,time Column names for the subject id, the case indicator
#'   (1 = case, 0 = control), and the visit time.
#' @param covariates Character vector of covariate columns to adjust for.
#' @param slope Random slope, \code{"off"} (default) or \code{"on"}.
#' @param innovation Residual model. \code{"iid"} (default) uses independent
#'   residuals. \code{"ar1"} uses residuals that are correlated over time
#'   (AR(1)/OU).
#'
#' @return A numeric matrix with one row per row of \code{data} and one column
#'   per marker. The columns are named by marker.
#'
#' @examples
#' data(ipeb_example)
#' train <- subset(ipeb_example, split == "train")
#' \donttest{
#' R <- ipeb_innovations(train, markers = c("m1", "m2", "m3"))
#' head(R)
#' }
#'
#' @seealso \code{\link{ipeb}}
#' @export
ipeb_innovations <- function(data, markers, reference_ids = NULL,
                             id = "id", case = "case", time = "time",
                             covariates = character(0),
                             slope = c("off", "on"),
                             innovation = c("iid", "ar1")) {
  slope <- match.arg(slope)
  innovation <- match.arg(innovation)
  if (!is.data.frame(data)) stop("`data` must be a data.frame.", call. = FALSE)
  req <- c(id, case, time, markers, covariates)
  miss <- setdiff(req, names(data))
  if (length(miss)) stop("Columns not found in `data`: ", paste(miss, collapse = ", "), call. = FALSE)

  d <- as.data.frame(data)
  d$IDvar <- d[[id]]
  d$D <- as.integer(d[[case]])
  d[[time]] <- as.numeric(d[[time]])
  for (m in markers) d[[m]] <- as.numeric(d[[m]])
  if (is.null(reference_ids)) reference_ids <- unique(d$IDvar)

  use_slope <- slope == "on"
  ar1 <- innovation == "ar1"

  cov_models <- .cov_fit(d, reference_ids, markers, covariates)
  d <- .cov_apply(d, cov_models)
  X <- do.call(cbind, lapply(markers, function(col) {
    p <- .uni_fit(d, reference_ids, col, time_col = time, h_col = time,
                  use_slope = use_slope, ar1 = ar1)
    .uni_apply_marker(d, p, col, time_col = time, h_col = time)
  }))
  colnames(X) <- markers
  X
}
