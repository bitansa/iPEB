# Redraw all simulation figures from the saved result files.
#
# The scenario scripts save their results in results/. This script reads them
# and draws the figures again in a few seconds, without running a simulation.
# To change the size or fonts of every figure, edit FIG in figures.R.
# Run from this folder:  source("make_figures.R")

source("sim_helpers.R")
source("figures.R")

# Read the per-cohort results of one scenario, or NULL if the file is missing.
read_long <- function(name) {
  f <- out_file(paste0(name, "_per_cohort.csv"))
  if (!file.exists(f)) {
    cat("Not found:", f, "Run the scenario script first.\n")
    return(NULL)
  }
  utils::read.csv(f, stringsAsFactors = FALSE)
}

roc_file <- out_file("S1_mean_ROC.csv")
if (file.exists(roc_file)) {
  fig_S1_roc(utils::read.csv(roc_file))
} else {
  cat("Not found:", roc_file, "Run reproduce_S1.R once to save it.\n")
}

s2 <- read_long("S2")
if (!is.null(s2)) {
  fig_S2_leadtime(s2)
  fig_S2_trajectories(GEN_S2)
}

s3 <- read_long("S3")
if (!is.null(s3)) {
  fig_S3_sensitivity(s3)
  fig_S3_trajectories(GEN_S3)
}

s4 <- read_long("S4")
if (!is.null(s4)) fig_S4_sensitivity(s4)

smry_file <- out_file("factorial_summary.csv")
if (file.exists(smry_file)) {
  fig_factorial(utils::read.csv(smry_file, stringsAsFactors = FALSE))
} else {
  cat("Not found:", smry_file, "Run reproduce_factorial.R first.\n")
}

cat("Figures redrawn in", OUT_DIR, "\n")
