# Posterior probability of death for each case

[`brms::posterior_linpred()`](https://mc-stan.org/rstantools/reference/posterior_linpred.html)
gives each case's `prob`, the probability of death before anything about
the case's outcome has been observed. For a case still unresolved at the
cut-off after `y` days of follow-up, this updates `prob` with that
follow-up by Bayes' rule (the censored branch of the cure likelihood):
\$\$\pi = \frac{p \\ S_D(y)}{p \\ S_D(y) + (1 - p) \\ S_R(y)}\$\$ where
`S_D` and `S_R` are the survivor functions of the death and recovery
delays, censored for the day of onset and truncated at each delay's
`max`, and `S_R = 1` when the fit has no `recovery_delay`. A fit with a
`loss_prior` replaces each survivor function `S` with `l + (1 - l) S`,
where `l` is the probability that a case with that outcome is lost to
follow-up. A case already resolved by the cut-off has a deterministic
`pi`: 1 for an observed death, 0 for a recovery or a resolved non-death.

## Usage

``` r
posterior_prob_death(object)
```

## Arguments

- object:

  A `cfrnow_fit` from
  [`fit_cfr()`](https://epiforecasts.io/cfrnow/reference/fit_cfr.md).

## Value

A `draws_df` with one `pi[<i>]` column per case, in the row order of
`object$data`, holding posterior draws of the probability of death.

## Details

A case with little follow-up (small `y`) has `S_D(y)` close to 1, so its
`pi` sits close to its (covariate-specific) `prob`; only once it has
been followed for close to the typical delay does `pi` move away from
`prob` towards 0 or 1. Averaging `pi` over cases grouped by onset date
therefore gives the expected fatal fraction for each onset period
without needing a time trend in `prob`. For intervals on the fraction
that actually dies, draw each case's outcome from its `pi` before
averaging. Estimates for the most recent periods, whose cases have had
little follow-up, lean towards the fitted `prob` for those cases'
covariates rather than their eventual outcome.

Works for any of the supported delay families and any `prob` or delay
`formula`, since the per-case parameters come from
`posterior_linpred()`.

## See also

Other fit:
[`fit_cfr()`](https://epiforecasts.io/cfrnow/reference/fit_cfr.md),
[`posterior_cumulative_incidence()`](https://epiforecasts.io/cfrnow/reference/posterior_cumulative_incidence.md),
[`pp_check_cfr()`](https://epiforecasts.io/cfrnow/reference/pp_check_cfr.md),
[`summary.cfrnow_fit()`](https://epiforecasts.io/cfrnow/reference/summary.cfrnow_fit.md)

## Examples

``` r
# a saved fit_cfr() fit to a simulated line list, with `prob` and the
# delay depending on a two-level `group`
fit <- readRDS(
  system.file("extdata", "example_fit.rds", package = "cfrnow")
)
pi <- posterior_prob_death(fit)

# real-time CFR by onset week: draw each case's outcome from its pi, then
# take the fatal fraction of the cases in each week
pi <- posterior::as_draws_matrix(pi)
fatal <- matrix(rbinom(length(pi), 1, pi), nrow(pi))
week <- cut(fit$cfrnow$onset, "week")
by_week <- vapply(split(seq_along(week), week), function(i) {
  rowMeans(fatal[, i, drop = FALSE])
}, numeric(nrow(fatal)))
apply(by_week, 2, stats::quantile, probs = c(0.025, 0.5, 0.975))
#>       2025-12-29 2026-01-05 2026-01-12 2026-01-19 2026-01-26 2026-02-02
#> 2.5%   0.5666667  0.3275862  0.3650794  0.4000000  0.4179104  0.4259259
#> 50%    0.5666667  0.3275862  0.3650794  0.4000000  0.4328358  0.4629630
#> 97.5%  0.6000000  0.3448276  0.3809524  0.4333333  0.4776119  0.5555556
#>       2026-02-09 2026-02-16 2026-02-23
#> 2.5%   0.3703704  0.2833333  0.1666667
#> 50%    0.4629630  0.4166667  0.4166667
#> 97.5%  0.5745370  0.5500000  0.7500000
```
