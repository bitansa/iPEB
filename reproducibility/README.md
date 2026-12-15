# Reproducibility

Scripts that reproduce the analyses in the iPEB paper with the package. They
are not part of the CRAN package. The scripts need iPEB 0.2.0 or later.
Install it from this repository:

```r
devtools::install()                                   # from a local copy of the repository
remotes::install_github("bitansa/iPEB@revision")      # or from GitHub
```

## Simulations

The scripts are in `simulations/`. They only need `library(iPEB)`. Shared code
is in `sim_helpers.R`. Each scenario script writes these files to
`simulations/results/`:

- `<name>_per_cohort.csv`: every simulated cohort, method and metric.
- `<name>_summary.csv`: mean and standard deviation over cohorts.
- `<name>_paired.csv`: paired differences between methods with 95% intervals.
- figures as 300-dpi PNG files, and the R session information.

Scenario 2 also writes `S2_lead_same_cases.csv`, the lead-time difference on
the cases that two methods both detect. The factorial study also writes
`factorial_counts.csv`, the number of cells where iPEB is better or worse.
The check script writes `check_subject_level_per_cohort.csv` and
`check_subject_level_summary.csv`.

The files `reproduce_*_means.csv` and `reproduce_factorial_*_by_cell.csv` in
`simulations/` are the results of version 0.1.1. The scripts read the
`reproduce_*_means.csv` files and `reproduce_factorial_SensW_by_cell.csv` to
check that the methods that did not change still give the same numbers.

| Script | What it shows |
|--------|---------------|
| `reproduce_S1.R` | Scenario 1. Each case rises in one of two markers. Sensitivity objective. |
| `reproduce_S2.R` | Scenario 2. One marker rises early and one rises late. Both objectives. |
| `reproduce_S3.R` | Scenario 3. Drift over time and serial correlation. Value of the layer. |
| `reproduce_S4.R` | Scenario 4. Uneven visit spacing. Value of using the gaps. |
| `reproduce_factorial.R` | The 48-cell factorial study. This is the long run. Each finished cell is saved in `results/factorial_cell_*.rds`, so a stopped run continues where it left off. Delete these files to start over. |
| `check_subject_level_optimum.R` | Compares the closed-form weights with a direct search on subject-level sensitivity. |

```r
setwd("simulations")
source("reproduce_S1.R")   # the other scripts run the same way
```

### Figures

All plotting code is in `figures.R`. The scenario scripts call it at the end
of each run. `make_figures.R` redraws every figure from the saved files in
`results/` in a few seconds, without running a simulation again:

```r
source("make_figures.R")
```

To change the size or fonts of all figures, edit `FIG` at the top of
`figures.R`. Scenario 1 also saves its mean ROC curve in `S1_mean_ROC.csv` for
this purpose.

### Methods compared

- **iPEB** under the sensitivity objective and, where stated, the lead-time
  objective.
- **PEB** on a fixed panel or on a single marker, computed with
  `ipeb_innovations()`.
- **Equal weights** and **PCA-1** (factorial study).
- **Logistic (current)**: logistic regression on the current marker values.
- **Logistic (current + change)**: also uses the change since the previous
  visit.

The two logistic methods use `stats::glm` with its default settings and a
single threshold for all subjects. They do not use the subject's history.

### Metrics

| Name | Meaning |
|------|---------|
| `Sens` | Share of cases with any visit above the threshold. |
| `Lead` | Median lead time in years among detected cases. |
| `SpecVisit` | Per-visit specificity. |
| `SpecSubj` | Share of control subjects with no visit above the threshold. |
| `SensSubjCal` | Sensitivity when the threshold is set to give the target per-subject specificity. |
| `AUC` | Area under the ROC curve of per-subject detection against per-visit false positives. |
| `AUCsubj` | Subject-level AUC, based on each subject's highest score. |
| `SensSignal` | Share of cases with a visit above the threshold after the markers start to rise. |
| `MeanLead` | Mean lead time in years over all cases. A case that is not detected counts as zero. |
| `Early1`, `Early2` | Share of all cases detected at least 1 or 2 years before diagnosis. |

The threshold is always set on the training control visits and then applied
to the test subjects.

In a simulation the day when the markers start to rise is known. A visit
before that day can only be above the threshold by chance. The last three
measures count only visits after that day. `Early1` is reported for Scenario 2
only, because in the other scenarios the markers start to rise one year before
diagnosis. `Early2` is zero in every scenario for the same reason. In the lung data that day is not known, so every visit before
diagnosis counts.

## Lung cohort

The PLCO data are available from the NCI Cancer Data Access System (CDAS)
under its data-use agreement. They are not included here. This folder has a
synthetic six-marker cohort with the same structure instead.

```r
setwd("lung")
source("make_synthetic_lung.R")   # writes synthetic_lung.csv
source("reproduce_lung.R")        # runs the full analysis on it
```

All analysis steps are in `lung/lung_functions.R`. The same functions are run
on the PLCO data for the paper. The only difference is that the paper uses the
original PEB code for the fixed panels, and this example uses the iPEB package.
The analysis has three parts:

1. A fixed center split, with bootstrap 95% intervals and exact McNemar tests.
2. Leave-one-center-out, so that every subject is scored by a model that did
   not see it.
3. The lead-time objective for a range of sensitivity floors.

Parts 1 and 2 are reported twice: with thresholds set for per-visit
specificity and with thresholds set for per-subject specificity.

On the synthetic data the numbers are examples only. To reproduce the paper,
point the script at your own approved CDAS extract with the same columns.
