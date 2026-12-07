# Contributing to cfrnow

Thank you for helping.
This guide covers the basics.

## Issues

- Search the [issues](https://github.com/epiforecasts/cfrnow/issues) before opening a new one.
- For a bug, give a small reproducible example and the output you expected.
- For questions, use the [epinowcast forum](https://community.epinowcast.org/) instead.

## Pull requests

- Open an issue first for anything larger than a small fix, so we can agree the approach.
- Work on a branch, and keep each pull request to one change.
- Add or update tests in `tests/testthat/` for any change to behaviour.
- Run `devtools::document()`, `devtools::test()` and `lintr::lint_package()` before pushing.
- Write documentation in UK English, one sentence per line.
- Pages that fit models are `.Rmd.orig` files in `vignettes/` and `vignettes/articles/`. Edit the `.Rmd.orig`, not the knitted `.Rmd`.
- The render-vignettes workflow knits them. Run it on your branch to update the knitted pages; do not knit them locally.

## Code of Conduct

Please note that cfrnow is released with a [Contributor Code of Conduct](https://github.com/epiforecasts/.github/blob/main/CODE_OF_CONDUCT.md).
By contributing to this project, you agree to abide by its terms.
