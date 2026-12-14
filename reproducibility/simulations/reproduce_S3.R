# Scenario 3: drift over time and serial correlation.
#
# Healthy subjects drift over time (random slope) and their residuals are
# correlated between visits. A layer with only a random intercept reads this
# drift as signal. This scenario shows the value of the full iPEB layer.
# iPEB uses the sensitivity objective.
#
# Methods compared.
#   Logistic (current)            logistic regression on the current values
#   Logistic (current + change)   also uses the change since the previous visit
#   PEB (intercept, i.i.d.)       fixed panel, simple layer
#   iPEB (intercept, i.i.d.)      learned weights, simple layer
#   iPEB (slope + OU)             learned weights, full layer
#
# Output in results/: S3_per_cohort.csv, S3_summary.csv, S3_paired.csv,
# S3_sensitivity.png, S3_trajectories.png and S3_session.txt.
# Run from this folder:  source("reproduce_S3.R")

source("sim_helpers.R")
source("figures.R")

gen   <- GEN_S3    # scenario settings (see sim_helpers.R)
ONSET <- ONSET_S3  # the markers start to rise 365 days before diagnosis
R    <- 200       # number of simulated cohorts
SPEC <- 0.95      # target per-visit specificity

one_cohort <- function(r) {
  df  <- do.call(simulate_cohort, c(gen, seed = r))
  tr  <- split_ids(df, train_frac = 0.7, seed = 100 + r)
  te  <- !(df$IDvar %in% tr)
  ctr <- df$IDvar %in% tr & df$D == 0
  ev  <- function(s) eval_test(s, df, te, ctr, SPEC, ONSET)
  train <- df[df$IDvar %in% tr, ]

  peb <- ipeb_innovations(df, "composite", reference_ids = tr, id = "IDvar", case = "D",
                          time = "t", slope = "off", innovation = "iid")[, 1]

  fit_ipeb <- function(slope, innovation) {
    fit <- ipeb(train, markers = c("M1", "M2"),
                id = "IDvar", case = "D", time = "t", time_to_dx = "draw_to_dx_days",
                objective = "sensitivity", alpha = SPEC, slope = slope, innovation = innovation)
    predict(fit, df)
  }
  ip_simple <- fit_ipeb("off", "iid")
  ip_full   <- fit_ipeb("on", "ar1")

  base <- baseline_scores(df, tr, c("M1", "M2"))

  rbind(`Logistic (current)` = ev(base$current),
        `Logistic (current + change)` = ev(base$change),
        `PEB (intercept, i.i.d.)` = ev(peb),
        `iPEB (intercept, i.i.d.)` = ev(ip_simple),
        `iPEB (slope + OU)` = ev(ip_full))
}

acc <- run_cohorts(R, one_cohort)
arr <- stack_runs(acc)

cat(sprintf("\nScenario 3: mean (sd) over %d cohorts\n", length(acc)))
print_summary(arr, c("AUC", "Sens", "Lead", "SensSignal", "SpecVisit", "SpecSubj", "SensSubjCal"))

res <- write_results(arr, "S3", ref = "iPEB (slope + OU)")
cat("\nPaired differences, iPEB (slope + OU) minus each method, with 95% intervals\n")
print_paired(res$paired, c("AUC", "Sens", "SensSignal", "SensSubjCal"))
write_session("S3")

# Check against the submitted paper. These three methods did not change.
compare_with_submitted(arr, "reproduce_S3_means.csv",
                       c(`PEB (intercept, i.i.d.)` = "PEB (intercept, i.i.d.)",
                         `iPEB (intercept, i.i.d.)` = "iPEB (intercept, i.i.d.)",
                         `iPEB (slope + OU)` = "iPEB (slope + OU)"))

# Figures (see figures.R).
fig_S3_sensitivity(long_table(arr))
fig_S3_trajectories(gen)
cat("Wrote the S3 files to", OUT_DIR, "\n")
