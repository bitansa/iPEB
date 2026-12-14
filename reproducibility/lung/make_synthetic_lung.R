# Create a synthetic lung cohort for reproduce_lung.R.
#
# The cohort has the same structure as the PLCO lung data: ten centers,
# three covariates, uneven visit times, four strong markers and two weak ones.
# Every value is simulated. The real PLCO data cannot be shared.
# The results from this cohort will not match the paper.
# Run from this folder:  source("make_synthetic_lung.R")
# It writes synthetic_lung.csv.

set.seed(20260501)

markers <- c("CA125", "CEA", "CYFRA21", "PSFTPB", "OPN", "HE4")  # the fixed panel uses the first four
n_subj  <- 2000
p_case  <- 0.16
centers <- 1:10

make_subject <- function(idx) {
  is_case <- stats::rbinom(1, 1, p_case)
  center  <- sample(centers, 1)
  k       <- sample(2:6, 1)
  gaps    <- pmax(round(stats::rnorm(k - 1, 365, 45)), 120)
  last    <- if (is_case) sample(30:700, 1) else sample(250:1200, 1)
  ttd     <- rev(cumsum(c(last, gaps)))                 # days to diagnosis, far to near
  time    <- (max(ttd) - ttd) / 365.25
  age     <- round(stats::rnorm(1, 62, 5))
  batch   <- sample(1:4, 1)
  yr      <- sample(1993:2001, 1)

  b0  <- stats::rnorm(6, mean = c(2.5, 2.0, 1.5, 2.0, 3.0, 2.5), sd = 0.8)
  eps <- sapply(1:6, function(j) as.numeric(stats::arima.sim(list(ar = 0.4), k)) * 0.5)
  Y   <- sweep(eps, 2, b0, "+") + (age - 62) * 0.01     # small age effect
  if (is_case) {
    ramp <- pmax(0, (730 - ttd) / 730)                  # rise over the last 2 years
    Y <- Y + outer(ramp, c(1.5, 1.8, 1.2, 1.6, 0.5, 0.6))  # four strong markers, two weak
  }
  out <- data.frame(id = idx, case = is_case, center = center, time = time,
                    time_to_dx = ttd, age = age, batch = batch, study_year = yr)
  out[markers] <- Y
  out
}

lung <- do.call(rbind, lapply(seq_len(n_subj), make_subject))
write.csv(lung, "synthetic_lung.csv", row.names = FALSE)
message(sprintf("Wrote synthetic_lung.csv: %d rows, %d subjects (%d cases).",
                nrow(lung), n_subj, sum(tapply(lung$case, lung$id, max))))
