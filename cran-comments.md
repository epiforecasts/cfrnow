## Resubmission

This is a resubmission. In this version I have:

* Removed `\dontrun{}` from all examples.
* The examples of the functions that work on a fitted model now load a fit saved in `inst/extdata` and run unconditionally.
* The `fit_cfr()` example is in `\donttest{}`: it compiles a Stan model, which takes about two minutes.

## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new release.
* The spell checker flags "CFR", "Charniga" and "al". "CFR" abbreviates "case fatality ratio", spelled out at its first use in the Description; "Charniga et al." is a cited reference.

## Notes for the reviewers

* `cmdstanr` is a suggested package available from the Stan r-universe, listed under `Additional_repositories`. Tests and vignette chunks that fit models run only when `cmdstanr` and CmdStan are installed. The examples use the default `rstan` backend.
* The `fit_cfr()` example compiles a Stan model through `rstan`. With RcppEigen 0.5.0.1-1 this compilation fails where AVX is enabled, which is an upstream incompatibility between RcppEigen and StanHeaders (https://github.com/stan-dev/rstan/issues/1204). It does not occur with RcppEigen 0.3.4.0.2 or without AVX.
