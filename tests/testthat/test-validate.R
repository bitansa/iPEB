test_that("missing marker columns raise an informative error", {
  data(ipeb_example)
  expect_error(ipeb(ipeb_example, markers = "not_a_marker"), "not found")
})

test_that("alpha outside (0, 1) is rejected", {
  data(ipeb_example)
  expect_error(
    ipeb(ipeb_example, markers = "m1", alpha = 1.5),
    "between 0 and 1")
})

test_that("a non-0/1 case column is rejected", {
  data(ipeb_example)
  bad <- ipeb_example
  bad$case <- bad$case + 1L
  expect_error(ipeb(bad, markers = "m1"), "0/1")
})

test_that("evaluate rejects invalid specificities", {
  skip_on_cran()
  data(ipeb_example)
  tr <- subset(ipeb_example, split == "train")
  te <- subset(ipeb_example, split == "test")
  fit <- ipeb(tr, markers = c("m1", "m2"), objective = "sensitivity",
              innovation = "iid", slope = "off")
  expect_error(evaluate(fit, te, specificities = 1.2), "between 0 and 1")
})

test_that("the removed combined objective gives an informative error", {
  data(ipeb_example)
  expect_error(ipeb(ipeb_example, markers = "m1", objective = "combined"),
               "removed")
})

test_that("sens_floor outside [0, 1] is rejected", {
  data(ipeb_example)
  expect_error(ipeb(ipeb_example, markers = "m1", objective = "leadtime",
                    sens_floor = 1.2), "sens_floor")
})

test_that("invalid window, n_markers and validation_frac are rejected", {
  data(ipeb_example)
  expect_error(ipeb(ipeb_example, markers = "m1", window = 0), "window")
  expect_error(ipeb(ipeb_example, markers = "m1", n_markers = 0), "n_markers")
  expect_error(ipeb(ipeb_example, markers = "m1", validation_frac = 1),
               "validation_frac")
  expect_error(ipeb(ipeb_example, markers = "m1", objective = "leadtime",
                    sens_floor = NA), "sens_floor")
})

test_that("evaluate can use its own detection window", {
  skip_on_cran()
  data(ipeb_example)
  tr <- subset(ipeb_example, split == "train")
  te <- subset(ipeb_example, split == "test")
  fit <- ipeb(tr, markers = c("m1", "m2"), objective = "sensitivity",
              innovation = "iid", slope = "off", seed = 1)
  all_visits <- evaluate(fit, te, specificities = 0.90)
  last_year <- evaluate(fit, te, specificities = 0.90, window = 12)
  expect_equal(nrow(last_year), 1L)
  # A shorter window can only remove detections.
  expect_lte(last_year$sensitivity, all_visits$sensitivity + 1e-12)
  expect_error(evaluate(fit, te, specificities = 0.90, window = 0), "window")
})
