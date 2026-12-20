# rAMOPLS 1.0.1 (odrangel7 fork)

## Bug fixes (2026-12-20)

* `fun_kopls()`: the tolerance retry loop now stops at the first tolerance
  that fits. Previously `j <- 100` inside `for (j in 1:100)` did not leave the
  loop, so all 100 tolerances were always tried (100 kOPLS fits per model),
  the last one (`tol` underflowed to 0) won, and an earlier success could be
  overwritten by a later failure. The tolerance sequence `10^-(5*j)` is
  unchanged. `solve(tol = )` only gates the singularity check, so fitted
  values do not change; runs are about 100x fewer kOPLS calls.
* `fun_kopls()`: a fit that fails at every tolerance now emits the error text
  with `message(conditionMessage(e))` and returns `NULL`. Previously
  `message(<condition>)` re-signalled the error, so an enclosing
  `tryCatch(error = )` caught it as a fatal error.
* `fun_AMOPLS()` now returns `NULL` when the kOPLS fit is `NULL`. This makes
  the existing guards live: `fun_temp_perm()` drops a failed permutation, and
  `run_AMOPLS()` stops with "Resolve the collinearity problems in the data"
  when the unpermuted fit fails.

## New

* `run_AMOPLS()` returns `perm_dropped`, a data.frame with columns `Effect`
  (the effect codes used in the permutation output, e.g. `"1"`, `"2"`,
  `"12"`) and `n_dropped` (integer, 0 when none). It is stored in every
  `orthoNb_<k>` element and, summed over the orthogonal models, at the top
  level of the result. The top-level counts are summed over the orthogonal
  models; N = nb_perm - n_dropped holds per orthogonal model only, so with
  several `nb_compo_orthos` use `orthoNb_<k>$perm_dropped`. With subsampling,
  counts are summed over the subsampling runs.
* Permutation p-values are computed over the permutations that completed,
  N = nb_perm - n_dropped, with the existing convention
  p = #(permuted >= observed) / N, floored at 1/N when no permutation reaches
  the observed value (not the (b + 1) / (N + 1) convention). If no permutation
  completed for an effect, its p-value is `NA` with a warning. `PermNb` still
  reports the requested `nb_perm`.
* `fun_plot_ortho()` iterates only over the `orthoNb_<k>` elements.
* Version bumped to 1.0.1 so `packageVersion()` distinguishes this build.
* Tests updated for the new result shape; `test-perm_dropped.R` covers forced
  permutation failures, the N = nb_perm - n_dropped denominator, the all-dropped
  NA + warning case and the failed unpermuted fit.

## Not changed

* `koplsModel_custom()` still calls the post-loop
  `solve(t(Tp[[nox + 1]]) %*% Tp[[nox + 1]])` without `tol`, so a
  near-singular final component fails at every tolerance and the fit is
  dropped (permutation) or stops (unpermuted fit).
