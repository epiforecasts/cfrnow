
<!-- README.md is generated from README.Rmd. Please edit that file -->

# cfrnow <img src="man/figures/logo.png" align="right" height="139" alt="cfrnow logo" />

<!-- badges: start -->

[![R-CMD-check](https://github.com/epiforecasts/cfrnow/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/epiforecasts/cfrnow/actions/workflows/R-CMD-check.yaml)
[![codecov](https://codecov.io/gh/epiforecasts/cfrnow/branch/main/graph/badge.svg)](https://app.codecov.io/gh/epiforecasts/cfrnow)
[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
<!-- badges: end -->

Real-time case fatality ratio (CFR) estimation from line-list data,
using a Bayesian mixture-cure survival model. `cfrnow` is registered as
an [epidist](https://epidist.epinowcast.org/) model type, so `prob` (the
fitted event probability – a CFR when the line list runs from onset to
death) and the onset-to-death delay both take `brms` formulas. You can
put covariates (or a time-varying effect) on either.

## Installation

Install the released version of `cfrnow` from CRAN:

``` r
install.packages("cfrnow")
```

or the development version from the epiforecasts r-universe:

``` r
install.packages(
  "cfrnow",
  repos = c(
    "https://epiforecasts.r-universe.dev",
    getOption("repos")
  )
)
```

This pulls in the packages `cfrnow` builds on
([epidist](https://epidist.epinowcast.org/),
[brms](https://paulbuerkner.com/brms/),
[primarycensored](https://primarycensored.epinowcast.org/) and
[distspec](https://epiforecasts.io/distspec/)). The development version
needs the development version of epidist from GitHub.

Fitting runs through CmdStan, so you also need
[cmdstanr](https://mc-stan.org/cmdstanr/) and a CmdStan install:

``` r
# install.packages("cmdstanr", repos = c("https://stan-dev.r-universe.dev", getOption("repos")))
cmdstanr::check_cmdstan_toolchain()
cmdstanr::install_cmdstan()
```

## Why

The naive `deaths / cases` ratio runs low in real time, because recent
cases have not had time to die yet. Switching to *resolved* cases,
`deaths / (deaths + recoveries)`, overshoots the other way: deaths
resolve faster than recoveries, so the resolved set is top-heavy with
deaths.

`cfrnow` conditions on neither. Each case is fatal with probability
`prob`; a fatal case dies after an interval-censored onset-to-death
delay `F`; and a case still unresolved at the cut-off is right-censored,
contributing `1 - prob * F(t)` (it is either non-fatal or fatal but not
yet resolved). Hold `F` fixed and you recover the Ghani/Nishiura
estimator ([Ghani et al. 2005](https://doi.org/10.1093/aje/kwi230);
[Nishiura et al. 2009](https://doi.org/10.1371/journal.pone.0006852));
here the model co-estimates `F` and carries its uncertainty through.
Give it recovery dates and the two-outcome fit uses onset-to-recovery
timing as well.
[primarycensored](https://primarycensored.epinowcast.org/) handles the
onset interval-censoring and the real-time right-truncation of `F`.

## Usage

``` r
library(cfrnow)
library(distspec) # delays for simulate_linelist()
#> 
#> Attaching package: 'distspec'
#> The following objects are masked from 'package:stats':
#> 
#>     Gamma, sd

# your own onset_date / death_date line list, or a simulated one
set.seed(1)
ll <- simulate_linelist(
  n = 400, cfr = 0.55, onset_days = 45,
  delay = Gamma(mean = 12.75, sd = 7)
)
cure <- as_epidist_cure_model(ll, obs_time = as.Date("2026-02-20"))
table(cure$outcome) # 1 = death, 0 = unresolved
#> 
#>   0   1 
#> 221 179
```

Fit the model with `epidist::epidist()`. cfrnow sets default priors, and
`prior` replaces any of them with a `brms` prior. For a lognormal delay
the intercept is the log-scale mean, and `sigma` is on the log scale.
`prob` is on the logit scale. It is weakly identified early on, so its
prior matters.

``` r
library(brms)
onset_to_death <- prior(normal(2.41, 0.2), class = "Intercept") +
  prior(normal(-0.67, 0.3), class = "Intercept", dpar = "sigma")
fit <- epidist::epidist(cure, prior = onset_to_death)
summarise_cfr(fit)
#>     quantity   mean   q2.5    q50  q97.5  rhat ess_bulk
#> 1       prob  0.560  0.505  0.560  0.615 1.001     3100
#> 2 delay_mean 12.700 11.600 12.700 13.900 1.000     3300
#> 3   delay_sd  7.100  6.200  7.000  8.200 1.000     3000
```

Swap the family, fix the delay with `constant()` priors (the
Ghani/Nishiura estimator), or add recovery dates. Covariates, or a
smooth on time, go on `prob` through the `formula`:

``` r
epidist::epidist(cure, family = stats::Gamma(link = "log")) # gamma
epidist::epidist(cure,
  prior = prior(constant(2.41), class = "Intercept") +
    prior(constant(-0.67), class = "Intercept", dpar = "sigma")
) # fixed delay

# two-outcome: recorded recoveries are timed by a second delay
llr <- simulate_linelist(
  n = 400, cfr = 0.55, onset_days = 45,
  delay = Gamma(mean = 12.75, sd = 7), recovery = LogNormal(2.9, 0.5)
)
cure_r <- as_epidist_cure_model(llr, obs_time = as.Date("2026-02-20"))
epidist::epidist(cure_r, prior = onset_to_death)

# covariate / time-varying CFR: line-list columns are kept, so the formula
# can use them (the onset date is kept as `onset`).
ll$age_group <- sample(c("<65", "65+"), nrow(ll), replace = TRUE)
cure_c <- as_epidist_cure_model(ll, obs_time = as.Date("2026-02-20"))
epidist::epidist(cure_c,
  formula = bf(mu ~ 1, prob ~ age_group), prior = onset_to_death
)
```

Pass `obs_time = NULL` to `as_epidist_cure_model()` for a retrospective
fit (it reduces to the naive ratio with the delay as a nuisance).

Your line list needs `onset_date` and `death_date` (`NA` for cases that
have not died). Optional `onset_lower`/`onset_upper` widen the onset
censoring, and a `recovery_date` column switches on the two-outcome fit
that also times recoveries. `summarise_cfr()` reports `rhat`/`ess_bulk`
(and `recovery_mean`/`_sd` when recoveries are used) and flags
`cfr_low_information` when the CFR posterior has barely moved from its
prior, which is expected early on, when the estimate is prior-driven.

## Assumptions and caveats

The correction fixes a *timing* bias; it cannot repair the data. Worth
reading before you quote a number:

- Deaths need to be ascertained completely. A death that never reaches
  the line list (a community death outside a treatment centre, say)
  looks like a survivor and drags the CFR down. This is the main worry
  wherever ascertainment is centred on treatment centres.
- Put the death *notification* date in `death_date`, not the true date
  of death. A case counts as a death once its `death_date` is on or
  before the cut-off, so the notification date lets the censoring absorb
  any reporting lag and keeps `prob` correct. The delay the model then
  works with is onset-to-notification, so read `delay_mean`/`delay_sd`
  (and any biological delay prior) in that light. With no reporting lag,
  plain death dates are fine.
- The delay and CFR are taken as stationary and homogeneous unless you
  say otherwise: one delay and one CFR for the whole outbreak. Put a
  formula on `prob` (a smooth on time, say) to let it vary.
- The delay family is a modelling choice, not something the fit learns.
  Gamma, lognormal and Weibull differ in tail weight (how fast a recent
  case counts as “probably cured”), and sparse data can’t tell them
  apart, so refit with another to check sensitivity.
- Recovery timing leans on complete discharge data. In the two-outcome
  fit a case that really recovered but whose recovery went unrecorded
  stays censored and drifts toward the fatal branch over time, biasing
  `prob` *up*. The death-only fit (no `recovery_date`) sidesteps this,
  so prefer it where discharge recording is patchy, or set `loss` in
  `as_epidist_cure_model()` to allow for outcomes that are never
  recorded.
