# Check: are the closed-form weights also best for subject-level sensitivity?
#
# The closed-form weights are derived for one visit at a time.
# Sensitivity is counted per subject: a case is detected if any visit is
# above the threshold. This script asks whether a direct search on
# subject-level sensitivity would do better than the closed form.
#
# With two markers the weights are a direction in the plane, so every
# direction can be tried. The script tries 720 directions (every half
# degree) and the closed form itself. It keeps the one with the highest
# subject-level sensitivity on the training data. If several tie, the one
# closest to the closed form is kept. Both sets of weights are then scored on
# the test data.
#
# The check uses the scalar layer and the settings of Scenarios 1, 2 and 3.
#
# Output in results/: check_subject_level_per_cohort.csv,
# check_subject_level_summary.csv and check_subject_level_session.txt.
# Run from this folder:  source("check_subject_level_optimum.R")

source("sim_helpers.R")

R    <- 200       # number of simulated cohorts per scenario
SPEC <- 0.95      # target per-visit specificity

scenarios <- list(
  S1 = list(gen = GEN_S1, slope = "on", innovation = "iid"),
  S2 = list(gen = GEN_S2, slope = "on", innovation = "iid"),
  S3 = list(gen = GEN_S3, slope = "on", innovation = "ar1"))

# All directions that are tried, one per row.
ANGLES <- seq(0, 2 * pi, length.out = 721)[-721]
DIRECTIONS <- cbind(cos(ANGLES), sin(ANGLES))

one_cohort <- function(r, sc) {
  df  <- do.call(simulate_cohort, c(sc$gen, seed = r))
  tr  <- split_ids(df, train_frac = 0.7, seed = 100 + r)
  itr <- df$IDvar %in% tr
  te  <- !itr
  ctr <- itr & df$D == 0

  # Innovations of the two markers.
  Rm <- ipeb_innovations(df, c("M1", "M2"), reference_ids = tr, id = "IDvar", case = "D",
                         time = "t", slope = sc$slope, innovation = sc$innovation)

  # Closed-form weights from the training data, as in the package.
  Sig <- stats::cov(Rm[ctr, ])
  mu  <- colMeans(Rm[itr & df$D == 1, ]) - colMeans(Rm[ctr, ])
  w_closed <- as.numeric(solve(Sig + diag(1e-6, 2), mu))
  w_closed <- w_closed / sqrt(sum(w_closed^2))

  # Subject-level sensitivity of weights `w` on the chosen rows.
  # The threshold always comes from the training control visits.
  sens <- function(w, rows) {
    s <- as.numeric(Rm %*% w)
    thr <- quantile(s[ctr], SPEC, na.rm = TRUE, type = 8)
    mean(case_leads(s[rows], df$D[rows], df$IDvar[rows], df$draw_to_dx_days[rows], thr) > 0)
  }

  # Direct search over all directions and the closed form, on the training data.
  cand <- rbind(DIRECTIONS, w_closed)
  train_sens <- apply(cand, 1, sens, rows = itr)
  best <- which(train_sens >= max(train_sens) - 1e-12)
  closeness <- as.numeric(cand[best, , drop = FALSE] %*% w_closed)
  w_search <- as.numeric(cand[best[which.max(closeness)], ])

  c(TrainClosed = sens(w_closed, itr), TrainSearch = sens(w_search, itr),
    TestClosed = sens(w_closed, te), TestSearch = sens(w_search, te),
    AngleDegrees = acos(min(1, sum(w_closed * w_search))) * 180 / pi)
}

per_cohort <- list()
summary_rows <- list()
for (name in names(scenarios)) {
  sc <- scenarios[[name]]
  acc <- run_cohorts(R, function(r) one_cohort(r, sc))
  m <- do.call(rbind, acc)
  per_cohort[[name]] <- data.frame(scenario = name, cohort = names(acc), m, row.names = NULL)

  # Paired difference: direct search minus closed form.
  ci_train <- paired_ci(m[, "TrainSearch"] - m[, "TrainClosed"])
  ci_test  <- paired_ci(m[, "TestSearch"] - m[, "TestClosed"])
  summary_rows[[name]] <- data.frame(
    scenario = name, cohorts = nrow(m),
    train_closed = mean(m[, "TrainClosed"]), train_search = mean(m[, "TrainSearch"]),
    train_diff = ci_train[["diff"]], train_lower = ci_train[["lower"]], train_upper = ci_train[["upper"]],
    test_closed = mean(m[, "TestClosed"]), test_search = mean(m[, "TestSearch"]),
    test_diff = ci_test[["diff"]], test_lower = ci_test[["lower"]], test_upper = ci_test[["upper"]],
    mean_angle_degrees = mean(m[, "AngleDegrees"]))
}
per_cohort <- do.call(rbind, per_cohort)
smry <- do.call(rbind, summary_rows)

cat("\nSubject-level sensitivity: closed form and direct search\n")
cat("The differences are direct search minus closed form, with 95% intervals.\n")
print(format(smry, digits = 3), row.names = FALSE)
utils::write.csv(per_cohort, out_file("check_subject_level_per_cohort.csv"), row.names = FALSE)
utils::write.csv(smry, out_file("check_subject_level_summary.csv"), row.names = FALSE)
write_session("check_subject_level")
cat("Wrote the check files to", OUT_DIR, "\n")
