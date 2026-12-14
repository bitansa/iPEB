# Scenario 2: the two markers rise at different times.
#
# Every case rises in both markers. M1 rises early (two years before
# diagnosis). M2 rises late (three months before) but more sharply.
# The question is how early cases are detected.
#
# Methods compared.
#   Logistic (current)            logistic regression on the current values
#   Logistic (current + change)   also uses the change since the previous visit
#   PEB                           a fixed logistic panel through the PEB layer
#   PEB M1, PEB M2                each single marker through the PEB layer
#   iPEB (sensitivity)            learned weights, sensitivity objective
#   iPEB (lead time)              learned weights, lead-time objective
#
# The lead-time weights may lose some sensitivity on the training data.
# They must keep at least SENS_FLOOR of the sensitivity that the
# sensitivity weights reach.
#
# M1 starts to rise 730 days before diagnosis. The lead-time measures
# MeanLead and Early1 count only visits after that day.
#
# Output in results/: S2_per_cohort.csv, S2_summary.csv, S2_paired.csv,
# S2_lead_same_cases.csv, S2_leadtime.png, S2_trajectories.png and
# S2_session.txt.
# Run from this folder:  source("reproduce_S2.R")

source("sim_helpers.R")
source("figures.R")

gen        <- GEN_S2    # scenario settings (see sim_helpers.R)
ONSET      <- ONSET_S2  # M1 starts to rise 730 days before diagnosis
R          <- 200       # number of simulated cohorts
SPEC       <- 0.95      # target per-visit specificity
SLOPE      <- "on"
INNOV      <- "iid"
SENS_FLOOR <- 0.90      # sensitivity floor of the lead-time objective

one_cohort <- function(r) {
  df  <- do.call(simulate_cohort, c(gen, seed = r))
  tr  <- split_ids(df, train_frac = 0.7, seed = 100 + r)
  te  <- !(df$IDvar %in% tr)
  ctr <- df$IDvar %in% tr & df$D == 0
  ev  <- function(s) eval_test(s, df, te, ctr, SPEC, ONSET)
  train <- df[df$IDvar %in% tr, ]

  # Single markers and the fixed panel through the layer.
  Rm  <- ipeb_innovations(df, c("M1", "M2"), reference_ids = tr, id = "IDvar",
                          case = "D", time = "t", slope = SLOPE, innovation = INNOV)
  peb <- ipeb_innovations(df, "composite", reference_ids = tr, id = "IDvar",
                          case = "D", time = "t", slope = SLOPE, innovation = INNOV)[, 1]

  # iPEB under both objectives. The same seed gives both the same
  # validation split.
  fit_ipeb <- function(objective) {
    fit <- ipeb(train, markers = c("M1", "M2"),
                id = "IDvar", case = "D", time = "t", time_to_dx = "draw_to_dx_days",
                objective = objective, alpha = SPEC, slope = SLOPE, innovation = INNOV,
                sens_floor = SENS_FLOOR, seed = 1000 + r)
    predict(fit, df)
  }
  ip_sens <- fit_ipeb("sensitivity")
  ip_lead <- fit_ipeb("leadtime")

  base <- baseline_scores(df, tr, c("M1", "M2"))

  tab <- rbind(`Logistic (current)` = ev(base$current),
               `Logistic (current + change)` = ev(base$change),
               PEB = ev(peb),
               `PEB M1` = ev(Rm[, 1]),
               `PEB M2` = ev(Rm[, 2]),
               `iPEB (sensitivity)` = ev(ip_sens),
               `iPEB (lead time)` = ev(ip_lead))

  # Lead time on the cases that two methods both detect.
  ld <- function(s) test_leads(s, df, te, ctr, SPEC, ONSET)
  same <- rbind(`iPEB (lead time) vs PEB` = both_detected_lead(ld(ip_lead), ld(peb)),
                `iPEB (lead time) vs iPEB (sensitivity)` = both_detected_lead(ld(ip_lead), ld(ip_sens)))

  list(tab = tab, same = same)
}

acc <- run_cohorts(R, one_cohort)
arr <- stack_runs(lapply(acc, `[[`, "tab"))

cat(sprintf("\nScenario 2: mean (sd) over %d cohorts\n", length(acc)))
print_summary(arr, c("Sens", "SensSignal", "Lead", "MeanLead", "Early1", "SpecSubj", "SensSubjCal"))

res <- write_results(arr, "S2", ref = c("iPEB (lead time)", "iPEB (sensitivity)"))
cat("\nPaired differences with 95% intervals\n")
print_paired(res$paired, c("Sens", "SensSignal", "MeanLead", "Early1"))

# Lead time on the cases that both methods detect.
# A positive difference means the first method detects these cases earlier.
same <- stack_runs(lapply(acc, `[[`, "same"))
same_tab <- do.call(rbind, lapply(dimnames(same)$method, function(m) {
  ci <- paired_ci(same[m, "LeadDiffBoth", ])
  data.frame(comparison = m,
             mean_cases_both_detect = mean(same[m, "BothDetected", ]),
             lead_diff_years = ci[["diff"]], lower = ci[["lower"]], upper = ci[["upper"]])
}))
cat("\nLead-time difference in years on cases that both methods detect\n")
print(same_tab, row.names = FALSE)
utils::write.csv(same_tab, out_file("S2_lead_same_cases.csv"), row.names = FALSE)
write_session("S2")

# Check against the submitted paper. The three PEB rows did not change.
# The iPEB rows change because the lead-time objective is new.
compare_with_submitted(arr, "reproduce_S2_means.csv",
                       c(PEB = "PEB", `PEB M1` = "PEB M1", `PEB M2` = "PEB M2"))

# Figures (see figures.R).
fig_S2_leadtime(long_table(arr))
fig_S2_trajectories(gen)
cat("Wrote the S2 files to", OUT_DIR, "\n")
