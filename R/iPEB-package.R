#' iPEB: Improved Parametric Empirical Bayes for Longitudinal Biomarker Analysis
#'
#' The iPEB package fits the improved Parametric Empirical Bayes model. The
#' model extends parametric empirical Bayes in three ways. It takes the time
#' between visits into account. It can adjust for covariates. It combines
#' several markers with weights chosen for a clinical objective.
#'
#' The main function is \code{\link{ipeb}}, which fits the model on training
#' data. Fitted objects can score new subjects with \code{\link{predict.ipeb}}
#' and can be evaluated with \code{\link{evaluate}}. \code{\link{ipeb_run}}
#' fits and evaluates in one call.
#'
#' @section Data format:
#' Functions expect a long-format \code{data.frame} with one row per subject
#' and visit. It needs a subject identifier, a case indicator (1 = case,
#' 0 = control), one column per biomarker, a visit time, and the number of
#' days from each visit to diagnosis. Column names are given through the
#' function arguments.
#'
#' @keywords internal
#' @importFrom nlme lme corCAR1 lmeControl fixef VarCorr getVarCov
#' @importFrom stats as.formula ave coef cov lm median optim predict quantile var
#' @importFrom graphics abline barplot par
#' @importFrom utils combn
"_PACKAGE"
