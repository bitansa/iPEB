test_that(".auc is 1 for perfect ordering, 0 for reversed, 0.5 at chance", {
  expect_equal(iPEB:::.auc(c(1, 2, 3, 4), c(0, 0, 1, 1)), 1)     # cases have the highest scores
  expect_equal(iPEB:::.auc(c(1, 2, 3, 4), c(1, 1, 0, 0)), 0)     # cases have the lowest scores
  expect_equal(iPEB:::.auc(c(1, 2, 3, 4), c(1, 0, 0, 1)), 0.5)   # mixed order gives 0.5
})

test_that(".metrics returns the expected fields and honors the threshold", {
  score <- c(0, 0, 3, 3)
  D     <- c(0, 0, 1, 1)
  ids   <- c(1, 2, 3, 4)
  ttd   <- c(100, 100, 200, 300)
  ctrl  <- score[D == 0]
  mt <- iPEB:::.metrics(score, D, ids, ttd, ctrl, alpha = 0.95)
  expect_named(mt, c("SensW", "LT", "Spec", "Ref", "SpecSubj", "ELT",
                     "Early1", "Early2"))
  expect_equal(unname(mt["SensW"]), 1)      # both cases are above the threshold
  expect_true(mt["Spec"] >= 0 && mt["Spec"] <= 1)
})

# The metrics as they were written in version 0.1.x.
# The new `.metrics` must give the same sensitivity, lead time and specificity.
old_metrics <- function(score, D, ids, ttd, ctrl_score, alpha, window = Inf) {
  thr <- stats::quantile(ctrl_score, alpha, na.rm = TRUE, type = 8)
  wdays <- if (is.finite(window)) window * 30.4375 else Inf
  cids <- unique(ids[D == 1])
  lead <- vapply(cids, function(id) {
    v <- which(ids == id & ttd > 0 & ttd <= wdays & score > thr)
    if (length(v) == 0L) NA_real_ else max(ttd[v])
  }, numeric(1))
  SensW <- mean(!is.na(lead))
  LT <- if (all(is.na(lead))) 0 else stats::median(lead, na.rm = TRUE) / 365.25
  Spec <- mean(score[D == 0] <= thr, na.rm = TRUE)
  c(SensW = SensW, LT = LT, Spec = Spec, Ref = 1 - Spec)
}

test_that(".metrics reproduces the 0.1.x sensitivity, lead time, and specificity", {
  set.seed(42)
  n_id <- 60; k <- 5
  ids <- rep(seq_len(n_id), each = k)
  D <- rep(rep(c(0, 1), c(40, 20)), each = k)
  ttd <- rep(c(1500, 1100, 700, 300, -30), n_id) + round(runif(n_id * k, 0, 50))
  score <- rnorm(n_id * k) + D * pmax(0, (1600 - ttd) / 600)
  score[c(7, 211)] <- NA
  for (a in c(0.6, 0.9, 0.99)) for (w in c(Inf, 24)) {
    new <- iPEB:::.metrics(score, D, ids, ttd, score[D == 0], a, w)
    old <- old_metrics(score, D, ids, ttd, score[D == 0], a, w)
    expect_equal(new[c("SensW", "LT", "Spec", "Ref")], old)
  }
})

test_that(".metrics subject-level and all-case lead quantities are correct", {
  # Two controls. One of them is flagged once.
  # Three cases. One is detected 2.5 years before diagnosis.
  # One is detected 0.5 years before diagnosis. One is never detected.
  ids   <- c(1, 1, 2, 2, 3, 3, 4, 4, 5, 5)
  D     <- c(0, 0, 0, 0, 1, 1, 1, 1, 1, 1)
  ttd   <- c(NA, NA, NA, NA, 913.125, 182.625, 913.125, 182.625, 913.125, 182.625)
  score <- c(0, 0, 0, 5, 5, 5, 0, 5, 0, 0)
  mt <- iPEB:::.metrics(score, D, ids, ttd, ctrl_score = c(1, 1, 1, 1), alpha = 0.5)
  expect_equal(unname(mt["SensW"]), 2 / 3)
  expect_equal(unname(mt["Spec"]), 3 / 4)
  expect_equal(unname(mt["SpecSubj"]), 1 / 2)
  expect_equal(unname(mt["LT"]), 1.5)                    # median of 2.5 and 0.5
  expect_equal(unname(mt["ELT"]), (2.5 + 0.5 + 0) / 3)   # the missed case counts as 0
  expect_equal(unname(mt["Early1"]), 1 / 3)
  expect_equal(unname(mt["Early2"]), 1 / 3)
})

test_that("visits at or after diagnosis never count as detections", {
  ids <- c(1, 2, 2); D <- c(0, 1, 1); ttd <- c(NA, 0, -10)
  mt <- iPEB:::.metrics(c(0, 9, 9), D, ids, ttd, ctrl_score = 0, alpha = 0.5)
  expect_equal(unname(mt["SensW"]), 0)
  expect_equal(unname(mt["ELT"]), 0)
})

# Toy data with two markers.
# `late` is high only at the last visit before diagnosis.
# `early` is a little high at every visit of a case.
lead_toy <- function(seed = 1, n_ctrl = 150, n_case = 60) {
  set.seed(seed)
  n <- n_ctrl + n_case
  ids <- rep(seq_len(n), each = 4)
  D <- rep(rep(c(0, 1), c(n_ctrl, n_case)), each = 4)
  ttd <- rep(c(1095, 730, 365, 120), n)
  early <- rnorm(4 * n) + D * 2.2
  late  <- rnorm(4 * n) + D * ifelse(ttd <= 120, 5, 0)
  list(X = cbind(late = late, early = early), D = D, ids = ids, ttd = ttd)
}

test_that("the sensitivity objective returns the closed-form weights", {
  z <- lead_toy()
  w <- iPEB:::.learn_combiner(z$X, z$D, z$ids, z$ttd, alpha = 0.95, window = Inf,
                              objective = "sens")
  ctrl <- z$D == 0
  mu <- colMeans(z$X[!ctrl, ]) - colMeans(z$X[ctrl, ])
  w0 <- as.numeric(solve(stats::cov(z$X[ctrl, ]) + diag(1e-6, 2), mu))
  expect_equal(w, w0 / sqrt(sum(w0^2)))
  expect_equal(sum(w^2), 1)
})

test_that("the lead-time objective respects the sensitivity floor and never loses lead", {
  z <- lead_toy()
  met <- function(w) iPEB:::.metrics(as.numeric(z$X %*% w), z$D, z$ids, z$ttd,
                                     as.numeric(z$X[z$D == 0, ] %*% w), 0.95)
  w_s <- iPEB:::.learn_combiner(z$X, z$D, z$ids, z$ttd, 0.95, Inf, objective = "sens")
  m_s <- met(w_s)
  for (fl in c(0, 0.9, 1)) {
    w_l <- iPEB:::.learn_combiner(z$X, z$D, z$ids, z$ttd, 0.95, Inf,
                                  objective = "leadtime", sens_floor = fl)
    m_l <- met(w_l)
    expect_equal(sum(w_l^2), 1)
    expect_gte(unname(m_l["SensW"]), fl * unname(m_s["SensW"]) - 1e-9)
    expect_gte(unname(m_l["ELT"]), unname(m_s["ELT"]) - 1e-9)
  }
})

test_that("a single marker leaves nothing to optimize", {
  z <- lead_toy()
  X1 <- z$X[, "late", drop = FALSE]
  expect_equal(
    iPEB:::.learn_combiner(X1, z$D, z$ids, z$ttd, 0.95, Inf, objective = "leadtime"),
    iPEB:::.learn_combiner(X1, z$D, z$ids, z$ttd, 0.95, Inf, objective = "sens"))
})

test_that(".objective_value picks the right field", {
  mt <- c(SensW = 0.4, LT = 1, Spec = 0.95, Ref = 0.05, SpecSubj = 0.8,
          ELT = 0.7, Early1 = 0.2, Early2 = 0.1)
  expect_equal(iPEB:::.objective_value(mt, "sens"), 0.4)
  expect_equal(iPEB:::.objective_value(mt, "leadtime"), 0.7)
  expect_error(iPEB:::.objective_value(mt, "combined"), "Unknown objective")
})

test_that("an unseen factor level leaves only its own rows unadjusted", {
  set.seed(3)
  n <- 60
  d <- data.frame(IDvar = seq_len(n), D = 0,
                  batch = rep(c("a", "b", "c"), each = n / 3),
                  m = rnorm(n))
  d$m <- d$m + ifelse(d$batch == "b", 2, 0)
  fit_rows <- d$batch %in% c("a", "b")
  cm <- iPEB:::.cov_fit(d[fit_rows, ], d$IDvar[fit_rows], "m", "batch")
  out <- iPEB:::.cov_apply(d, cm)
  # Rows with the unseen level "c" keep their original values.
  expect_equal(out$m[d$batch == "c"], d$m[d$batch == "c"])
  # Rows with a seen level are adjusted to the control mean.
  expect_equal(mean(out$m[d$batch == "a"]), mean(out$m[d$batch == "b"]))
  expect_false(isTRUE(all.equal(out$m[d$batch == "b"], d$m[d$batch == "b"])))
})
