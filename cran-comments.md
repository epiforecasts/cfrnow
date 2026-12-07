## Before release

* `cfrnow` needs the development versions of `epidist` and `primarycensored`. A release needs CRAN releases of both that contain the hooks and functions it uses.
* Both `Remotes:` entries and the `.1000` version floors must then be dropped from DESCRIPTION, as CRAN does not allow them.
* A release must be archived on Zenodo so the README DOI badge resolves.
* The test environments and check results below must be updated from the final checks.

## Test environments

* GitHub Actions: ubuntu-latest (release, oldrel-1), windows-latest (release)
* GitHub Actions: `R CMD check --as-cran` on ubuntu-latest (release)

## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new submission.
* The spell checker may flag "CFR", "Charniga" and "et al." in the Description. "CFR" abbreviates "case fatality ratio", spelled out at its first use. The others are an author's name and "et al." in the references to the methods.
* The CRAN badge links in the README will resolve once the package is on CRAN.

## Notes for the reviewers

* `cfrnow` registers a model type with `epidist`. Users fit it with `epidist::epidist(as_epidist_cure_model(d))`.
* The examples that fit a model are wrapped in `\dontrun{}` because they compile a Stan model. The other examples run.
* Tests that compile or fit a Stan model do not run on CRAN.
* The vignettes are precomputed, so building them fits no models.
* `cmdstanr` is a suggested package from the Stan r-universe, listed under `Additional_repositories`.
