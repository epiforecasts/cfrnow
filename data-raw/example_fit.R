# Fit the model that the examples of the post-processing functions load, so
# that they run without compiling a Stan model.
#
# Rerun from the package root before each release, so the saved fit matches
# the current versions of cfrnow, epidist and brms. Install the package first,
# then run from the package root:
#   Rscript data-raw/example_fit.R

library(cfrnow)

set.seed(20261212)

ll <- simulate_linelist(n = 500, cfr = 0.4, delay = LogNormal(2.4, 0.5))
ll$group <- sample(c("a", "b"), nrow(ll), replace = TRUE)
d <- prepare_cfr_data(ll,
  obs_time = max(ll$onset_date) - 5,
  covariates = "group"
)

example_fit <- fit_cfr(d,
  delay = LogNormal(Normal(2.4, 0.2), Normal(0.5, 0.15)),
  formula = brms::bf(mu ~ group, prob ~ group),
  chains = 2, iter = 1000, refresh = 0, seed = 1
)

# The compiled model is most of the fit's size, and post-processing needs only
# the draws.
example_fit$fit@stanmodel <- methods::new("stanmodel")
example_fit$fit@.MISC <- new.env(parent = emptyenv())

saveRDS(example_fit, file.path("inst", "extdata", "example_fit.rds"))
