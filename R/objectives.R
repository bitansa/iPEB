# Objectives and evaluation metrics. All functions here are internal.
#
# The threshold is always set to the target per-visit specificity.
# This holds for every weight vector that is tried.
# So specificity is a fixed constraint and not a penalty.
#
# There are two objectives.
#   "sens"     Detect as many cases as possible.
#   "leadtime" Detect cases as early as possible.
#              Sensitivity must stay above a floor (see `sens_floor`).
#
# The lead-time objective uses the mean lead time over all cases.
# A case that is not detected counts as zero.
# Otherwise missing the cases that are found late would raise the lead time.

# Compute the metrics for one score at specificity `alpha`.
#
# The threshold is the `alpha` quantile of `ctrl_score`.
# Pass control visit scores to set per-visit specificity.
# Pass one maximum score per control subject to set per-subject specificity.
#
# A case is detected if any visit before diagnosis is above the threshold.
# If `window` is finite (in months), only visits inside that window count.
#
# Returns a named numeric vector.
#   SensW     share of cases detected
#   LT        median lead time in years among detected cases
#   Spec      per-visit specificity
#   Ref       1 - Spec
#   SpecSubj  share of control subjects with no visit above the threshold
#   ELT       mean lead time in years over all cases (undetected = 0)
#   Early1    share of all cases detected at least 1 year before diagnosis
#   Early2    share of all cases detected at least 2 years before diagnosis
.metrics <- function(score, D, ids, ttd, ctrl_score, alpha, window = Inf) {
  thr <- stats::quantile(ctrl_score, alpha, na.rm = TRUE, type = 8)
  wdays <- if (is.finite(window)) window * 30.4375 else Inf

  # Lead time of each case in days. Zero means the case was not detected.
  case_ids <- unique(ids[which(D == 1)])
  case_ids <- case_ids[!is.na(case_ids)]
  cr <- which(ids %in% case_ids)
  lead <- numeric(0)
  if (length(cr)) {
    hit <- ttd[cr] > 0 & ttd[cr] <= wdays & score[cr] > thr
    hit[is.na(hit)] <- FALSE
    days <- ifelse(hit, ttd[cr], 0)
    lead <- as.numeric(tapply(days, match(ids[cr], unique(ids[cr])), max))
  }
  det <- lead > 0
  n_case <- length(lead)
  SensW <- if (n_case) mean(det) else NaN
  LT <- if (any(det)) stats::median(lead[det]) / 365.25 else 0
  ELT <- if (n_case) mean(lead) / 365.25 else NaN
  Early1 <- if (n_case) mean(lead >= 365.25) else NaN
  Early2 <- if (n_case) mean(lead >= 730.5) else NaN

  # Specificity per visit and per subject.
  # Control visits with a missing score are left out of both.
  ct <- which(D == 0 & !is.na(score))
  Spec <- mean(score[ct] <= thr)
  SpecSubj <- NaN
  if (length(ct)) {
    flag <- score[ct] > thr
    flag[is.na(flag)] <- FALSE
    n_flag <- rowsum(as.integer(flag), match(ids[ct], unique(ids[ct])))
    SpecSubj <- mean(n_flag == 0)
  }

  c(SensW = SensW, LT = LT, Spec = Spec, Ref = 1 - Spec, SpecSubj = SpecSubj,
    ELT = ELT, Early1 = Early1, Early2 = Early2)
}

# Return the value of an objective from a `.metrics` vector.
# A larger value is better.
.objective_value <- function(mt, objective) {
  switch(objective,
    sens     = unname(mt["SensW"]),
    leadtime = unname(mt["ELT"]),
    stop("Unknown objective: ", objective))
}

# Rank-based AUC (Mann-Whitney). Returns NA if one class is missing.
.auc <- function(s, y) {
  ok <- is.finite(s) & !is.na(y)
  s <- s[ok]
  y <- y[ok]
  n1 <- sum(y == 1)
  n0 <- sum(y == 0)
  if (n1 == 0L || n0 == 0L) return(NA_real_)
  r <- rank(s)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# Subject-level AUC. Each subject is given its highest score over all visits.
.auc_subject <- function(score, D, ids) {
  ss <- tapply(score, ids, function(z) max(z, na.rm = TRUE))
  yy <- tapply(D, ids, function(z) max(z, na.rm = TRUE))
  .auc(as.numeric(ss), as.numeric(yy))
}
