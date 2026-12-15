# Summarise a mixture-cure CFR fit

Reports the corrected CFR and the onset-to-death delay (mean and sd, in
days) as posterior quantiles with convergence diagnostics (`rhat`,
`ess_bulk`). A fit with a `loss_prior` also reports the estimated
probability of being lost to follow-up, as `loss`, or as `loss_death`
and `loss_recovery` when the two outcomes have their own. The naive
`deaths / cases` ratio is returned as an attribute; in real time it
underestimates the corrected CFR because not every fatal case has died
by the cut-off.

## Usage

``` r
# S3 method for class 'cfrnow_fit'
summary(
  object,
  probs = c(0.025, 0.5, 0.975),
  info_tol = 0.9,
  ascertainment_ratio = 1,
  ...
)

# S3 method for class 'cfrnow_fit'
print(x, ...)
```

## Arguments

- object:

  A `cfrnow_fit` from
  [`fit_cfr()`](https://epiforecasts.io/cfrnow/reference/fit_cfr.md).

- probs:

  Quantiles to report.

- info_tol:

  Low-information threshold: flag when the CFR posterior sd is more than
  this fraction of the prior sd. Defaults to 0.9.

- ascertainment_ratio:

  Ratio `r` of the ascertainment probability of fatal to non-fatal cases
  (see Details). A single positive number; defaults to 1 (no
  correction).

- ...:

  Unused.

- x:

  A `cfrnow_fit`.

## Value

A data frame with one row per quantity: `prob` (or one `prob[<group>]`
row per group for a `prob ~ group` fit), `delay_mean` and `delay_sd`,
`recovery_mean` and `recovery_sd` for a two-outcome fit, and `loss` (or
`loss_death` and `loss_recovery`) for a fit with an estimated
`loss_prior`. It carries `naive_cfr`, `n_cases`, `n_deaths`,
`cfr_prior_sd`, `cfr_low_information` and `ascertainment_ratio`
attributes.

## Details

When few deaths have resolved (a young outbreak) the CFR is only weakly
identified and its posterior stays close to the prior. This is reported
via the `cfr_low_information` attribute: `TRUE` when the CFR posterior
sd exceeds `info_tol` times the prior sd.

For a `prob ~ group` fit the CFR varies by group, so one `prob[<group>]`
row is reported per group (grouping predictors must be factors or
characters), and the `cfr_low_information` flag is `NA` (only defined
for a single CFR).

The CFR the model fits is the fatality risk among *ascertained* cases.
When ascertainment is outcome-dependent – fatal and non-fatal cases
entering the line list at different rates – this differs from the
population CFR. `ascertainment_ratio` (`r`) is the ratio of the
ascertainment probability of fatal to non-fatal cases; the reported CFR
is shifted on the logit scale by `-log(r)`, so `r` \> 1 (fatal cases
over-ascertained) lowers it and `r` \< 1 (e.g. deaths not linked back to
cases) raises it. It is supplied, not fitted, and defaults to 1 (no
correction); because the correction is a post-hoc logit shift, sweep a
range of `r` to show its leverage rather than trusting a single value.

## See also

Other fit:
[`fit_cfr()`](https://epiforecasts.io/cfrnow/reference/fit_cfr.md),
[`posterior_cumulative_incidence()`](https://epiforecasts.io/cfrnow/reference/posterior_cumulative_incidence.md),
[`posterior_prob_death()`](https://epiforecasts.io/cfrnow/reference/posterior_prob_death.md),
[`pp_check_cfr()`](https://epiforecasts.io/cfrnow/reference/pp_check_cfr.md)

## Examples

``` r
# a saved fit_cfr() fit to a simulated line list, with `prob` and the
# delay depending on a two-level `group`
fit <- readRDS(
  system.file("extdata", "example_fit.rds", package = "cfrnow")
)
summary(fit)
#>     quantity       mean       q2.5        q50      q97.5      rhat ess_bulk
#> 1    prob[a]  0.4408456  0.3675504  0.4412782  0.5155787 0.9995887 1369.954
#> 2    prob[b]  0.4066743  0.3328672  0.4060231  0.4873251 1.0107335 1320.047
#> 3 delay_mean 12.5217073 11.1740351 12.4874401 14.1193913 1.0005996 1095.603
#> 4   delay_sd  6.8159064  5.4658272  6.7294975  8.5296471 0.9994481 1069.163
# fatal cases twice as likely to be ascertained as non-fatal ones
summary(fit, ascertainment_ratio = 2)
#>     quantity       mean       q2.5        q50      q97.5      rhat ess_bulk
#> 1    prob[a]  0.2835069  0.2251527  0.2831026  0.3473264 0.9996493 1369.954
#> 2    prob[b]  0.2560367  0.1996645  0.2547234  0.3221612 1.0104169 1320.047
#> 3 delay_mean 12.5217073 11.1740351 12.4874401 14.1193913 1.0005996 1095.603
#> 4   delay_sd  6.8159064  5.4658272  6.7294975  8.5296471 0.9994481 1069.163
```
