# Scenario 1: cases differ in which marker rises.
#
# Each case rises in only one of two markers, so a fixed panel misses cases.
# iPEB uses the sensitivity objective.
#
# Methods compared.
#   Logistic (current)            logistic regression on the current values
#   Logistic (current + change)   also uses the change since the previous visit
#   PEB                           a fixed logistic panel through the PEB layer
#   iPEB                          learned weights, sensitivity objective
#
# Output in results/: S1_per_cohort.csv, S1_summary.csv, S1_paired.csv,
# S1_mean_ROC.csv, S1_ROC.png and S1_session.txt.
# Run from this folder:  source("reproduce_S1.R")

source("sim_helpers.R")
source("figures.R")

gen   <- GEN_S1    # scenario settings (see sim_helpers.R)
ONSET <- ONSET_S1  # the markers start to rise 365 days before diagnosis
R     <- 200       # number of simulated cohorts (use fewer for a quick check)
SPEC  <- 0.95      # target per-visit specificity
SLOPE <- "on"      # 8 visits per subject, so the random slope is on
INNOV <- "iid"     # no serial correlation in this scenario

one_cohort <- function(r) {
  df  <- do.call(simulate_cohort, c(gen, seed = r))
  tr  <- split_ids(df, train_frac = 0.7, seed = 100 + r)
  te  <- !(df$IDvar %in% tr)
  ctr <- df$IDvar %in% tr & df$D == 0
  ev  <- function(s) eval_test(s, df, te, ctr, SPEC, ONSET)

  # PEB: the fixed panel scored through the layer.
  peb <- ipeb_innovations(df, markers = "composite", reference_ids = tr,
                          id = "IDvar", case = "D", time = "t",
                          slope = SLOPE, innovation = INNOV)[, 1]

  # iPEB: learned weights for M1 and M2.
  fit <- ipeb(df[df$IDvar %in% tr, ], markers = c("M1", "M2"),
              id = "IDvar", case = "D", time = "t", time_to_dx = "draw_to_dx_days",
              objective = "sensitivity", alpha = SPEC, slope = SLOPE, innovation = INNOV)
  ip <- predict(fit, df)

  # The two simple comparison methods.
  base <- baseline_scores(df, tr, c("M1", "M2"))

  list(tab = rbind(`Logistic (current)` = ev(base$current),
                   `Logistic (current + change)` = ev(base$change),
                   PEB = ev(peb),
                   iPEB = ev(ip)),
       roc_peb = roc_curve(peb[te], df$D[te], df$IDvar[te]),
       roc_ipeb = roc_curve(ip[te], df$D[te], df$IDvar[te]))
}

acc <- run_cohorts(R, one_cohort)
arr <- stack_runs(lapply(acc, `[[`, "tab"))

cat(sprintf("\nScenario 1: mean (sd) over %d cohorts\n", length(acc)))
print_summary(arr, c("AUC", "Sens", "Lead", "SensSignal", "SpecVisit", "SpecSubj", "SensSubjCal"))

res <- write_results(arr, "S1", ref = "iPEB")
cat("\nPaired differences, iPEB minus each method, with 95% intervals\n")
print_paired(res$paired, c("AUC", "Sens", "SensSignal", "SensSubjCal"))
write_session("S1")

# Check against the submitted paper. PEB and iPEB did not change.
compare_with_submitted(arr, "reproduce_S1_means.csv", c(PEB = "PEB", iPEB = "iPEB"))

# Mean test ROC curve of PEB and iPEB. It is saved so that the figure can be
# redrawn with make_figures.R.
g <- seq(0, 1, 0.02)
roc <- data.frame(fpr = g,
                  PEB = Reduce(`+`, lapply(acc, `[[`, "roc_peb")) / length(acc),
                  iPEB = Reduce(`+`, lapply(acc, `[[`, "roc_ipeb")) / length(acc))
utils::write.csv(roc, out_file("S1_mean_ROC.csv"), row.names = FALSE)

# Figure (see figures.R).
fig_S1_roc(roc)
cat("Wrote the S1 files to", OUT_DIR, "\n")
