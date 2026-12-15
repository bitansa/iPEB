## Submission

This is an update of iPEB from 0.1.1 to 0.2.0.

## Main changes

* The `"combined"` objective is removed. Passing it now gives a clear error.
* The lead-time objective is redefined with a sensitivity floor (`sens_floor`).
* `evaluate()` gains `level = c("visit", "subject")` and four more columns.
* `ipeb()` checks more of its arguments.

The full list is in NEWS.md.

## Test environments

* local: macOS, aarch64-apple-darwin23, R 4.6.1

## R CMD check results

0 errors | 0 warnings | 0 notes

## Reverse dependencies

None known.
