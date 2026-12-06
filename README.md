
<!-- README.md is generated from README.Rmd. Please edit that file -->

# Real-Time Case Fatality Ratio via a Mixture-Cure Survival Model <a href="https://epiforecasts.io/cfrnow/"><img src="man/figures/logo.png" align="right" height="139" alt="cfrnow website" /></a>

<!-- badges: start -->

[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![R-CMD-check](https://github.com/epiforecasts/cfrnow/actions/workflows/R-CMD-check.yaml/badge.svg?branch=main)](https://github.com/epiforecasts/cfrnow/actions/workflows/R-CMD-check.yaml)
[![Codecov test
coverage](https://codecov.io/gh/epiforecasts/cfrnow/branch/main/graph/badge.svg)](https://app.codecov.io/gh/epiforecasts/cfrnow)

[![Universe](https://epiforecasts.r-universe.dev/badges/cfrnow)](https://epiforecasts.r-universe.dev/cfrnow)
[![CRAN
status](https://www.r-pkg.org/badges/version/cfrnow)](https://cran.r-project.org/package=cfrnow)
[![CRAN
downloads](https://cranlogs.r-pkg.org/badges/grand-total/cfrnow)](https://cran.r-project.org/package=cfrnow)
[![MIT
license](https://img.shields.io/badge/License-MIT-blue.svg)](https://github.com/epiforecasts/cfrnow/blob/main/LICENSE)
[![GitHub
contributors](https://img.shields.io/github/contributors/epiforecasts/cfrnow)](https://github.com/epiforecasts/cfrnow/graphs/contributors)
[![DOI](https://zenodo.org/badge/1286402760.svg)](https://zenodo.org/badge/latestdoi/1286402760)
<!-- badges: end -->

## Summary

Estimates a real-time case fatality ratio (CFR) from line-list data
using a Bayesian mixture-cure survival model, registered as an ‘epidist’
model type so the CFR and the onset-to-death delay both take ‘brms’
formulas. Each case is fatal with probability equal to the CFR and, when
fatal, dies at an interval-censored onset-to-death delay; cases still
alive at the observation cut-off are right-censored, which corrects the
downward bias of the naive deaths / cases ratio in real time. The delay
is co-estimated with the censored delay distributions of
‘primarycensored’ (Abbott et al. 2026)
[doi:10.5281/zenodo.13632839](https://doi.org/10.5281/zenodo.13632839),
which adjust for interval censoring of both onset and death, building on
Park et al. (2024)
[doi:10.1101/2024.01.12.24301247](https://doi.org/10.1101/2024.01.12.24301247)
and Charniga et al. (2024)
[doi:10.1371/journal.pcbi.1012520](https://doi.org/10.1371/journal.pcbi.1012520).

## Quickstart

To learn more about `cfrnow` we recommend reading the vignettes in this
order:

- To get started, [estimating a real-time CFR from a line
  list](https://epiforecasts.io/cfrnow/articles/cfrnow.html).
- For the model behind it, [the cfrnow
  model](https://epiforecasts.io/cfrnow/articles/model.html).
- For CFRs by group, [stratified and partially pooled
  CFRs](https://epiforecasts.io/cfrnow/articles/stratified-cfr.html).
- For a CFR that changes during an outbreak, [real-time CFR over
  time](https://epiforecasts.io/cfrnow/articles/real-time-cfr.html).
- For common questions, [the
  FAQ](https://epiforecasts.io/cfrnow/articles/faq.html).

## Installation

<details>

<summary>

Installing the package
</summary>

You can install the latest version from our r-universe repository:

``` r
install.packages(
  "cfrnow",
  repos = c("https://epiforecasts.r-universe.dev", getOption("repos"))
)
```

To install the development version from GitHub (warning! this version
may contain breaking changes and/or bugs), use the [`pak`
package](https://pak.r-lib.org/):

``` r
pak::pak("epiforecasts/cfrnow")
```

Similarly, you can install historical versions by specifying the release
tag (e.g.,
[`v0.4.0`](https://github.com/epiforecasts/cfrnow/releases/tag/v0.4.0)):

``` r
pak::pak("epiforecasts/cfrnow@v0.4.0")
```

</details>

<details>

<summary>

Installing CmdStan (optional)
</summary>

By default `cfrnow` fits models with `rstan` through `brms`. To use the
`cmdstanr` backend instead, you need
[CmdStan](https://mc-stan.org/users/interfaces/cmdstan) and a working
C++ toolchain. See the [*Getting started with
`cmdstanr`*](https://mc-stan.org/cmdstanr/articles/cmdstanr.html)
vignette for details. The brief version is:

``` r
# `cmdstanr` is not a dependency of `cfrnow`, so install it yourself
install.packages(
  "cmdstanr",
  repos = c("https://stan-dev.r-universe.dev", getOption("repos"))
)

# once `cmdstanr` is installed
cmdstanr::install_cmdstan()
```

Then pass `backend = "cmdstanr"` to `epidist::epidist()`.

</details>

## Resources

<details>

<summary>

Organisation website
</summary>

The [epiforecasts website](https://epiforecasts.io/) links to our other
packages and projects.

</details>

<details>

<summary>

Community forum
</summary>

The [epinowcast community forum](https://community.epinowcast.org/) has
areas for [questions and
answers](https://community.epinowcast.org/c/interface/15) and [new
methods and tools](https://community.epinowcast.org/c/projects/11).

</details>

## Contributing

We welcome contributions and new contributors. Please check and add to
the [issues](https://github.com/epiforecasts/cfrnow/issues), or open a
[pull request](https://github.com/epiforecasts/cfrnow/pulls). See our
[contributing
guide](https://github.com/epiforecasts/cfrnow/blob/main/.github/CONTRIBUTING.md)
for more information.

### How to make a bug report or feature request

Please briefly describe your problem and the output you expect in an
[issue](https://github.com/epiforecasts/cfrnow/issues). If you have a
question, please ask on the [forum](https://community.epinowcast.org/)
instead.

### Code of Conduct

Please note that `cfrnow` is released with a [Contributor Code of
Conduct](https://github.com/epiforecasts/.github/blob/main/CODE_OF_CONDUCT.md).
By contributing to this project, you agree to abide by its terms.

## Citation

If you use `cfrnow` in your work, please consider citing it using
`citation("cfrnow")`.

<details>

<summary>

Package citation information
</summary>

``` r
citation("cfrnow")
To cite package 'cfrnow' in publications use:

  Funk S (????). _cfrnow: Real-Time Case Fatality Ratio via a
  Mixture-Cure Survival Model_. R package version 0.4.1.9000,
  <https://epiforecasts.io/cfrnow/>.

A BibTeX entry for LaTeX users is

  @Manual{,
    title = {cfrnow: Real-Time Case Fatality Ratio via a Mixture-Cure Survival Model},
    author = {Sebastian Funk},
    note = {R package version 0.4.1.9000},
    url = {https://epiforecasts.io/cfrnow/},
  }
```

</details>

If using our methodology, or the methodology on which ours is based,
please cite the relevant papers. This may include:

- [Methods for estimating the case fatality ratio for a novel, emerging
  infectious disease](https://doi.org/10.1093/aje/kwi230) by Ghani *et
  al.* (2005).
- [Early epidemiological assessment of the virulence of emerging
  infectious diseases](https://doi.org/10.1371/journal.pone.0006852) by
  Nishiura *et al.* (2009).
- [Estimating epidemiological delay distributions for infectious
  diseases](https://doi.org/10.1101/2024.01.12.24301247) by Park *et
  al.* (2024).
- [Best practices for estimating and reporting epidemiological delay
  distributions of infectious
  diseases](https://doi.org/10.1371/journal.pcbi.1012520) by Charniga
  *et al.* (2024).
- The [`primarycensored`](https://primarycensored.epinowcast.org/)
  package
  ([doi:10.5281/zenodo.13632839](https://doi.org/10.5281/zenodo.13632839)),
  which builds on Park *et al.* (2024) and Charniga *et al.* (2024),
  using `citation("primarycensored")`.
- The [`epidist`](https://epidist.epinowcast.org/) package, using
  `citation("epidist")`.

## Contributors

<!-- ALL-CONTRIBUTORS-LIST:START - Do not remove or modify this section -->

<!-- prettier-ignore-start -->

<!-- markdownlint-disable -->

All contributions to this project are gratefully acknowledged using the
[`allcontributors` package](https://github.com/ropensci/allcontributors)
following the [allcontributors](https://allcontributors.org)
specification. Contributions of any kind are welcome!

### Code

<a href="https://github.com/epiforecasts/cfrnow/commits?author=sbfnk">sbfnk</a>

### Issue Contributors

<a href="https://github.com/epiforecasts/cfrnow/issues?q=is%3Aissue+commenter%3Aseabbs">seabbs</a>

<!-- markdownlint-enable -->

<!-- prettier-ignore-end -->

<!-- ALL-CONTRIBUTORS-LIST:END -->
