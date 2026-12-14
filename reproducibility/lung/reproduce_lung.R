# Lung analysis on the synthetic cohort.
#
# The real PLCO data cannot be shared. They are available from the NCI
# Cancer Data Access System (CDAS). This script runs the same analysis on a
# simulated cohort with the same structure, so the numbers are examples only.
# All analysis steps are in lung_functions.R.
#
# First run make_synthetic_lung.R to create synthetic_lung.csv.
# Run from this folder:  source("reproduce_lung.R")
# The result files are written to the results folder.

source("../simulations/sim_helpers.R")
source("lung_functions.R")

lung <- read.csv("synthetic_lung.csv", stringsAsFactors = FALSE)
lung$batch <- factor(lung$batch)

markers6 <- c("CA125", "CEA", "CYFRA21", "PSFTPB", "OPN", "HE4")
cfg <- list(
  id = "id", case = "case", time = "time", ttd = "time_to_dx", center = "center",
  markers4 = markers6[1:4],          # the four markers of the fixed panel
  markers6 = markers6,
  covariates = c("age", "batch", "study_year"),
  panel4 = NULL,                     # no published score here, so one is fitted
  alpha = 0.60,                      # iPEB is fitted at 60% specificity
  specs = c(0.60, 0.95, 0.99),       # specificities that are reported
  sens_floor = 0.90,                 # sensitivity floor of the lead-time objective
  seed = 1,
  n_boot = 2000)

# Fixed center split: six training centers, the other four are held out.
train_centers <- c(2, 4, 5, 6, 8, 9)
train_ids <- unique(lung$id[lung$center %in% train_centers])

res <- run_lung_analysis(lung, train_ids, cfg, prefix = "synthetic_lung")
cat("These numbers come from simulated data. They are not the paper's results.\n")
