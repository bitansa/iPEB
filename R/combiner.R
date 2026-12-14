# Learn the marker weights. Internal.
# The weights are scaled so that their squares sum to one.
#
# Sensitivity objective.
#   The weights are the closed form w = Sigma^{-1} mu.
#   mu is the mean difference between case and control visits.
#   Sigma is the covariance of the control visits.
#   For the multivariate variant the inputs are already uncorrelated with
#   variance one, so Sigma = I.
#
# Lead-time objective.
#   Start from the closed-form weights.
#   Search for weights that give a larger mean lead time over all cases.
#   Sensitivity must stay at or above `sens_floor` times the sensitivity
#   of the closed-form weights on the same data.
#   The search is Nelder-Mead from several fixed starting points:
#     the closed form,
#     the closed form from case visits at least one year before diagnosis,
#     each single marker.
#   If no better weights meet the floor, the closed form is returned.
.learn_combiner <- function(X, D, ids, ttd, alpha, window,
                            objective = "sens", sens_floor = 0.90,
                            whitened = FALSE) {
  p <- ncol(X)
  ctrl <- D == 0
  case <- D == 1
  Sig <- if (whitened) diag(p) else stats::cov(X[ctrl, , drop = FALSE])
  mu_ctrl <- colMeans(X[ctrl, , drop = FALSE], na.rm = TRUE)
  unit <- function(w) w / sqrt(sum(w^2))
  closed_form <- function(mu) {
    w <- tryCatch(as.numeric(solve(Sig + diag(1e-6, p), mu)),
                  error = function(e) mu)
    unit(w)
  }
  mu <- colMeans(X[case, , drop = FALSE], na.rm = TRUE) - mu_ctrl
  w0 <- closed_form(mu)
  if (objective == "sens") return(w0)
  if (p == 1L) return(w0)

  # Metrics for a weight vector that is already scaled.
  Xc <- X[ctrl, , drop = FALSE]
  met_u <- function(wn) {
    .metrics(as.numeric(X %*% wn), D, ids, ttd, as.numeric(Xc %*% wn),
             alpha, window)
  }
  met <- function(w) met_u(unit(w))

  m0 <- met_u(w0)
  if (!is.finite(m0["SensW"]) || !is.finite(m0["ELT"])) return(w0)
  floor_val <- sens_floor * unname(m0["SensW"])
  eps <- 1e-9

  # The search minimizes this function.
  # Above the floor it is minus the mean lead time.
  # Below the floor it is a large value that shrinks as sensitivity rises.
  obj <- function(w) {
    if (!all(is.finite(w)) || sum(w^2) == 0) return(1e6)
    m <- met(w)
    short <- floor_val - unname(m["SensW"])
    if (!is.finite(short) || !is.finite(m["ELT"])) return(1e6)
    if (short > eps) return(1e3 * (1 + short))
    -unname(m["ELT"])
  }

  # Starting points for the search.
  starts <- list(w0)
  early <- which(D == 1 & !is.na(ttd) & ttd >= 365.25)
  if (length(early) >= 2L) {
    mu_e <- colMeans(X[early, , drop = FALSE], na.rm = TRUE) - mu_ctrl
    if (all(is.finite(mu_e)) && sum(mu_e^2) > 0) {
      starts <- c(starts, list(closed_form(mu_e)))
    }
  }
  for (j in seq_len(p)) {
    e <- numeric(p)
    e[j] <- if (is.finite(mu[j]) && mu[j] < 0) -1 else 1
    starts <- c(starts, list(e))
  }

  # Run the search from each starting point.
  cands <- list()
  for (s in starts) {
    fit <- tryCatch(stats::optim(s, obj, method = "Nelder-Mead",
                                 control = list(maxit = 300)),
                    error = function(e) NULL)
    if (!is.null(fit) && all(is.finite(fit$par)) && sum(fit$par^2) > 0) {
      cands <- c(cands, list(unit(fit$par)))
    }
  }

  # Keep the best result that meets the floor.
  # A tie goes to the result with higher sensitivity.
  # The closed form is kept if nothing is better.
  best <- w0
  best_elt <- unname(m0["ELT"])
  best_sens <- unname(m0["SensW"])
  for (w in cands) {
    m <- met_u(w)
    se <- unname(m["SensW"])
    el <- unname(m["ELT"])
    if (!is.finite(se) || !is.finite(el) || se < floor_val - eps) next
    better <- el > best_elt + eps
    tie <- abs(el - best_elt) <= eps && se > best_sens + eps
    if (better || tie) {
      best <- w
      best_elt <- max(best_elt, el)
      best_sens <- se
    }
  }
  best
}
