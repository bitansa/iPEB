# iPEB 0.2.0

* `print()` for a fitted model uses the same words as the documentation:
  variant, specificity per visit, and residual model.
* `ipeb()` now checks `window`, `n_markers` and `validation_frac` and stops
  with a clear message when one is not valid.
* The unused forward and best-subset selection code is removed. Selection was
  and is backward only. The package no longer imports `utils`.
* The Shiny app gains a choice of per-visit or per-subject specificity and a
  seed, and it labels the columns of the evaluation table.
* The `"combined"` objective is removed. The threshold is reset to the target
  specificity for every candidate weight vector, so its referral term was
  constant. It was the lead-time objective with a different weight on lead
  time. Passing `objective = "combined"` now gives a clear error.
* The lead-time objective is redefined. It now maximizes the mean detection lead
  over all cases (an undetected case counts as zero) subject to sensitivity
  staying at or above `sens_floor` (default 0.90) times the sensitivity of the
  closed-form sensitivity-objective weights on the training data. The search
  starts from several deterministic points and falls back to the closed form if
  nothing better satisfies the floor. Lead-time fits therefore differ from
  0.1.x. Sensitivity-objective fits are unchanged without feature selection.
  With `select = "backward"` subsets are now ranked by validation sensitivity
  alone. This can change the selected panel when markers have missing values
  or tied scores.
* `ipeb()` and `ipeb_run()` gain `sens_floor` (after `seed`). `ipeb_run()` also
  gains `level`, which is passed to `evaluate()`.
* Under the lead-time objective the scalar or multivariate variant is now
  chosen by the validation mean lead time, among variants that keep
  `sens_floor` of the best validation sensitivity. The sensitivity objective
  still chooses by validation sensitivity.
* The internal penalty profiles (`lambda`) are gone. The fitted object no
  longer has a `lambda` element. It gains `sens_floor` and `train_ctrl_max`.
* Rows with a missing case indicator are no longer counted as an extra
  undetected case when computing sensitivity.
* `evaluate()` gains `level = c("visit", "subject")`. With `level = "subject"`
  the threshold is calibrated on each training control subject's maximum score,
  so the target is the share of control subjects never flagged.
* `evaluate()` returns four additional columns: `subject_specificity`,
  `mean_lead_all`, `early_1y`, and `early_2y`. Existing columns are unchanged.
* The Shiny app drops the combined objective and exposes the sensitivity floor.
* Covariate adjustment of new data no longer fails as a whole when a factor
  covariate has a level that was not present at fitting. Only the rows with
  the unseen level are left unadjusted. This also applies during fitting. So
  fits with a factor covariate whose levels are not all present among the
  training controls can differ from 0.1.x.

# iPEB 0.1.1

* Addressed CRAN reviewer feedback on the initial submission: removed the single
  quotes around the acronym PEB in the Description (quotes are reserved for
  package, software, and API names), and changed the `run_app()` example from
  `\dontrun{}` to `if (interactive()) { ... }`.

# iPEB 0.1.0

* First release.
* `ipeb()` and `ipeb_run()` accept an optional `seed` argument that fixes the
  internal validation split, making a fit exactly reproducible.
* `ipeb()` fits the improved Parametric Empirical Bayes model on training data:
  a time-gap-aware standardization layer (random intercept, optional random
  slope, optional AR(1)/OU residual autocorrelation), optional covariate
  adjustment, objective-driven weighting (sensitivity, lead-time, or combined
  objective), optional feature selection, and an automatically chosen scalar or
  multivariate combiner.
* `predict()` scores new subjects, and `evaluate()` reports per-patient
  sensitivity and lead time with per-visit specificity at user-chosen operating
  points.
* `ipeb_run()` provides a one-call fit-and-evaluate wrapper.
* `ipeb_innovations()` exposes the time-gap-aware standardization layer, so
  history-adjusted baselines can be built from the same layer as iPEB.
* `print()`, `summary()`, and `plot()` methods for fitted `ipeb` objects.
* Ships a small synthetic longitudinal example dataset, `ipeb_example`.
