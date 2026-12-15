## Resubmission

This is a resubmission. In this version I have:

* Replaced `\dontrun{}` in all examples. The examples of the functions that work on a fitted model load a fit saved in `inst/extdata` and run unwrapped.
* Wrapped the `fit_cfr()` example in `\donttest{}`, as it compiles a Stan model, which takes about two minutes.

## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new release.
* The spell checker flags "CFR" (case fatality ratio) and "Charniga et al." (a cited reference).
