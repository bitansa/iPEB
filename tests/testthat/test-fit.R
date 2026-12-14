test_that("ipeb fits, predicts, and returns a well-formed object", {
  skip_on_cran()
  data(ipeb_example)
  tr <- subset(ipeb_example, split == "train")
  te <- subset(ipeb_example, split == "test")
  fit <- ipeb(tr, markers = c("m1", "m2", "m3"), objective = "sensitivity",
              innovation = "iid", slope = "off")
  expect_s3_class(fit, "ipeb")
  expect_length(fit$weights, 3)
  expect_true(fit$variant %in% c("scalar", "mv"))
  sc <- predict(fit, te)
  expect_length(sc, nrow(te))
  expect_true(all(is.finite(sc)))
})

test_that("evaluate returns one row per specificity with valid ranges", {
  skip_on_cran()
  data(ipeb_example)
  tr <- subset(ipeb_example, split == "train")
  te <- subset(ipeb_example, split == "test")
  fit <- ipeb(tr, markers = c("m1", "m2", "m3"), objective = "sensitivity",
              innovation = "iid", slope = "off")
  ev <- evaluate(fit, te, specificities = c(0.90, 0.95))
  expect_equal(nrow(ev), 2L)
  expect_true(all(c("specificity", "sensitivity", "lead_time",
                    "realized_specificity", "auc") %in% names(ev)))
  expect_true(all(ev$sensitivity >= 0 & ev$sensitivity <= 1))
})

test_that("ipeb_run wraps fit and evaluate", {
  skip_on_cran()
  data(ipeb_example)
  tr <- subset(ipeb_example, split == "train")
  te <- subset(ipeb_example, split == "test")
  res <- ipeb_run(tr, te, markers = c("m1", "m2", "m3"),
                  objective = "sensitivity", innovation = "iid", slope = "off",
                  specificities = 0.95)
  expect_named(res, c("fit", "evaluation"))
  expect_s3_class(res$fit, "ipeb")
  expect_equal(nrow(res$evaluation), 1L)
})

test_that("feature selection reduces the panel to the target size", {
  skip_on_cran()
  data(ipeb_example)
  tr <- subset(ipeb_example, split == "train")
  fit <- ipeb(tr, markers = c("m1", "m2", "m3"), objective = "sensitivity",
              innovation = "iid", slope = "off", select = "backward", n_markers = 2)
  expect_lte(length(fit$markers), 2L)
})

test_that("the lead-time objective fits and records its sensitivity floor", {
  skip_on_cran()
  data(ipeb_example)
  tr <- subset(ipeb_example, split == "train")
  te <- subset(ipeb_example, split == "test")
  fit <- ipeb(tr, markers = c("m1", "m2", "m3"), objective = "leadtime",
              sens_floor = 0.8, innovation = "iid", slope = "off", seed = 1)
  expect_s3_class(fit, "ipeb")
  expect_equal(fit$sens_floor, 0.8)
  expect_equal(sum(fit$weights^2), 1)
  expect_output(print(fit), "Sensitivity floor")
  ev <- evaluate(fit, te, specificities = 0.95)
  expect_equal(nrow(ev), 1L)
})

test_that("a seeded sensitivity fit is reproducible and ignores sens_floor", {
  skip_on_cran()
  data(ipeb_example)
  tr <- subset(ipeb_example, split == "train")
  f1 <- ipeb(tr, markers = c("m1", "m2", "m3"), innovation = "iid",
             slope = "off", seed = 7)
  f2 <- ipeb(tr, markers = c("m1", "m2", "m3"), innovation = "iid",
             slope = "off", seed = 7, sens_floor = 0.5)
  expect_equal(f1$weights, f2$weights)
  expect_identical(f1$variant, f2$variant)
  expect_true(is.na(f1$sens_floor))
})

test_that("evaluate reports the new columns and subject-level calibration", {
  skip_on_cran()
  data(ipeb_example)
  tr <- subset(ipeb_example, split == "train")
  te <- subset(ipeb_example, split == "test")
  fit <- ipeb(tr, markers = c("m1", "m2", "m3"), innovation = "iid",
              slope = "off", seed = 1)
  ev_v <- evaluate(fit, te, specificities = c(0.90, 0.95))
  ev_s <- evaluate(fit, te, specificities = c(0.90, 0.95), level = "subject")
  new_cols <- c("subject_specificity", "mean_lead_all", "early_1y", "early_2y")
  expect_true(all(new_cols %in% names(ev_v)))
  expect_identical(names(ev_v), names(ev_s))
  for (ev in list(ev_v, ev_s)) {
    num <- unlist(ev[c("sensitivity", "realized_specificity",
                       "subject_specificity", "early_1y", "early_2y")])
    expect_true(all(num >= 0 & num <= 1))
    expect_true(all(ev$mean_lead_all >= 0))
    # A higher specificity gives a higher threshold.
    expect_true(ev$sensitivity[2] <= ev$sensitivity[1] + 1e-12)
    expect_true(ev$subject_specificity[2] >= ev$subject_specificity[1] - 1e-12)
  }
  expect_true(all(ev_v$early_2y <= ev_v$early_1y + 1e-12))
  expect_true(all(ev_v$early_1y <= ev_v$sensitivity + 1e-12))
  expect_equal(ev_v$auc, ev_s$auc)
  # On the training controls the per-subject specificity is close to its target.
  tr_s <- evaluate(fit, tr, specificities = 0.90, level = "subject")
  expect_equal(tr_s$subject_specificity, 0.90, tolerance = 0.03)
})

test_that("evaluate(level = 'subject') explains itself on a 0.1.x object", {
  skip_on_cran()
  data(ipeb_example)
  tr <- subset(ipeb_example, split == "train")
  fit <- ipeb(tr, markers = c("m1", "m2"), innovation = "iid", slope = "off")
  fit$train_ctrl_max <- NULL
  expect_error(evaluate(fit, tr, level = "subject"), "older version of iPEB")
})

test_that("the lead-time objective works with feature selection", {
  skip_on_cran()
  data(ipeb_example)
  tr <- subset(ipeb_example, split == "train")
  fit <- ipeb(tr, markers = c("m1", "m2", "m3"), objective = "leadtime",
              innovation = "iid", slope = "off", select = "backward",
              n_markers = 2, seed = 1)
  expect_lte(length(fit$markers), 2L)
  expect_equal(sum(fit$weights^2), 1)
})

test_that("ipeb_run passes the level to evaluate", {
  skip_on_cran()
  data(ipeb_example)
  tr <- subset(ipeb_example, split == "train")
  te <- subset(ipeb_example, split == "test")
  res <- ipeb_run(tr, te, markers = c("m1", "m2"), innovation = "iid",
                  slope = "off", specificities = 0.90, level = "subject", seed = 1)
  direct <- evaluate(res$fit, te, specificities = 0.90, level = "subject")
  expect_equal(res$evaluation, direct)
})
