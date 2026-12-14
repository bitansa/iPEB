#' Synthetic longitudinal biomarker example
#'
#' A small simulated longitudinal cohort used to illustrate the package. Each
#' subject has several visits at uneven times and three biomarkers. In cases,
#' marker \code{m1} rises from about two years before diagnosis and marker
#' \code{m2} rises a few months before diagnosis. Marker \code{m3} carries no
#' signal. Controls have no rise. No real patient data are used.
#'
#' @format A data frame with one row per subject-visit and columns:
#' \describe{
#'   \item{id}{Subject identifier.}
#'   \item{case}{Case indicator (1 = case, 0 = control).}
#'   \item{time}{Visit time in years since the subject's first visit.}
#'   \item{time_to_dx}{Days from the visit to diagnosis (positive).}
#'   \item{m1, m2, m3}{Biomarker measurements.}
#'   \item{split}{Suggested \code{"train"}/\code{"test"} split by subject.}
#' }
#' @source Simulated by \code{data-raw/make_example.R}.
"ipeb_example"
