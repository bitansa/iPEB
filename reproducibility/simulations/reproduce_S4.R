# Scenario 4: uneven visit spacing.
#
# This is the model of Scenario 3 on an uneven visit schedule. The gap between
# visits is 3 months, 6 months, 1 year or 2 years, drawn at random. So the
# follow-up is also longer than in Scenario 3. Healthy subjects drift over
# time. Their noise is correlated over time, less so for longer gaps. The
# correlation is 0.6 at a gap of one year. A rule that ignores the gap reads
# long gaps as signal. Cases and controls draw their schedules in the same
# way, so the spacing itself says nothing about case status. iPEB uses the
# sensitivity objective.
#
# The fixed panel of PEB is a logistic regression on the last visit of all
# subjects of the cohort. This can only help PEB.
#
# Methods compared.
#   Logistic (current)            logistic regression on the current values
#   Logistic (current + change)   also uses the change since the previous visit
#   PEB (ignores gaps)            fixed panel, intercept only, i.i.d. residuals
#   iPEB (uses gaps)              learned weights, random slope, OU residuals
#
# Output in results/: S4_per_cohort.csv, S4_summary.csv, S4_paired.csv,
# S4_sensitivity.png and S4_session.txt.
# Run from this folder:  source("reproduce_S4.R")

source("sim_helpers.R")
source("figures.R")

gen <- list(n_ctrl = 600, n_case = 200, K = 8, dmin = 90,
            gap_pool = c(90, 180, 365, 730),          # 3 mo, 6 mo, 1 yr, 2 yr
            mu = 10, tau = 2, sd_noise = 1, trend_sd = 1.5, ar_phi = 0.6,
            hi_base_frac = 0.20, hi_base_shift = 8,
            pA = 0.60, delta1 = 6, delta2 = 6, leadA = 365, leadB = 365)
R     <- 200      # number of simulated cohorts
SPEC  <- 0.95     # target per-visit specificity
ONSET <- 365      # the markers start to rise 365 days before diagnosis

# Data generator with an uneven schedule.
# It has the same two markers as Scenarios 1 to 3.
# Each subject has its own visit times.
simulate_cohort_irregular <- function(n_ctrl, n_case, K, dmin, gap_pool,
                                      mu, tau, sd_noise, trend_sd, ar_phi,
                                      hi_base_frac, hi_base_shift,
                                      pA, delta1, delta2, leadA, leadB, seed = 1) {
  set.seed(seed)
  ramp <- function(d2dx, lead) pmax(0, 1 - d2dx / lead)

  # OU residual. The correlation is ar_phi to the power of the gap in years.
  ou_noise <- function(d2) {
    n <- length(d2); x <- numeric(n); x[1] <- rnorm(1, 0, sd_noise)
    for (k in 2:n) {
      rho  <- ar_phi ^ (abs(d2[k - 1] - d2[k]) / 365.25)
      x[k] <- rho * x[k - 1] + rnorm(1, 0, sd_noise * sqrt(1 - rho^2))
    }
    x
  }

  make_subject <- function(id, D) {
    gaps <- sample(gap_pool, K - 1, replace = TRUE)
    d2   <- dmin + rev(cumsum(c(0, gaps)))            # days to diagnosis, down to dmin
    yr   <- (max(d2) - d2) / 365.25
    b1 <- rnorm(1, mu, tau); b2 <- rnorm(1, mu, tau)
    if (runif(1) < hi_base_frac) b2 <- b2 + hi_base_shift
    s1 <- rnorm(1, 0, trend_sd); s2 <- rnorm(1, 0, trend_sd)
    M1 <- b1 + s1 * yr + ou_noise(d2)
    M2 <- b2 + s2 * yr + ou_noise(d2)
    if (D == 1) {
      if (runif(1) < pA) M1 <- M1 + delta1 * ramp(d2, leadA)
      else               M2 <- M2 + delta2 * ramp(d2, leadB)
    }
    data.frame(IDvar = id, D = D, draw_to_dx_days = d2, t = -d2, M1 = M1, M2 = M2)
  }

  df <- do.call(rbind, c(
    lapply(seq_len(n_ctrl),          function(i) make_subject(sprintf("c%04d", i), 0)),
    lapply(seq_len(n_case) + n_ctrl, function(i) make_subject(sprintf("k%04d", i), 1))))
  df$obs_number <- ave(seq_len(nrow(df)), df$IDvar, FUN = seq_along)

  # Fixed panel: a logistic combination fitted on the last visit and then
  # kept fixed. It stands for a published fixed panel.
  fit_panel    <- glm(D ~ M1 + M2, family = binomial, data = df[df$obs_number == K, ])
  df$composite <- as.numeric(predict(fit_panel, newdata = df))
  df
}

one_cohort <- function(r) {
  df  <- do.call(simulate_cohort_irregular, c(gen, seed = r))
  tr  <- split_ids(df, train_frac = 0.7, seed = 100 + r)
  te  <- !(df$IDvar %in% tr)
  ctr <- (df$IDvar %in% tr) & df$D == 0
  ev  <- function(s) eval_test(s, df, te, ctr, SPEC, ONSET)

  # PEB that ignores the gaps: fixed panel, intercept only, i.i.d. residuals.
  peb <- ipeb_innovations(df, "composite", reference_ids = tr, id = "IDvar",
                          case = "D", time = "t", slope = "off", innovation = "iid")[, 1]

  # iPEB that uses the gaps: random slope and OU residuals.
  fit <- ipeb(df[df$IDvar %in% tr, ], markers = c("M1", "M2"),
              id = "IDvar", case = "D", time = "t", time_to_dx = "draw_to_dx_days",
              objective = "sensitivity", alpha = SPEC, slope = "on", innovation = "ar1")
  ip <- predict(fit, df)

  base <- baseline_scores(df, tr, c("M1", "M2"))

  rbind(`Logistic (current)` = ev(base$current),
        `Logistic (current + change)` = ev(base$change),
        `PEB (ignores gaps)` = ev(peb),
        `iPEB (uses gaps)` = ev(ip))
}

acc <- run_cohorts(R, one_cohort)
arr <- stack_runs(acc)

cat(sprintf("\nScenario 4: mean (sd) over %d cohorts\n", length(acc)))
print_summary(arr, c("AUC", "Sens", "Lead", "SensSignal", "SpecVisit", "SpecSubj", "SensSubjCal"))

res <- write_results(arr, "S4", ref = "iPEB (uses gaps)")
cat("\nPaired differences, iPEB minus each method, with 95% intervals\n")
print_paired(res$paired, c("AUC", "Sens", "SensSignal", "SensSubjCal"))
write_session("S4")

# Check against the submitted paper. These two methods did not change.
# Their old names were "PEB (gap-ignorant)" and "iPEB (gap-aware)".
compare_with_submitted(arr, "reproduce_S4_means.csv",
                       c(`PEB (ignores gaps)` = "PEB (gap-ignorant)",
                         `iPEB (uses gaps)` = "iPEB (gap-aware)"))

# Figure (see figures.R).
fig_S4_sensitivity(long_table(arr))
cat("Wrote the S4 files to", OUT_DIR, "\n")
