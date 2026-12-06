# Extracted from test-posterior_cumulative_incidence.R:96

# test -------------------------------------------------------------------------
testthat::skip_if_not_installed("cmdstanr")
testthat::skip_if(
    is.null(tryCatch(cmdstanr::cmdstan_version(), error = function(e) NULL)),
    "cmdstan not installed"
  )
set.seed(3)
ll <- simulate_linelist(
    n = 400, cfr = 0.4, delay = LogNormal(2.4, 0.5),
    recovery = LogNormal(2.6, 0.4)
  )
ll$group <- sample(c("a", "b"), nrow(ll), replace = TRUE)
d <- prepare_cfr_data(ll, obs_time = NULL, covariates = "group")
fit <- fit_cfr(d,
    delay = LogNormal(meanlog = Normal(2.4, 0.2), sdlog = Normal(0.5, 0.15)),
    recovery_delay = LogNormal(
      meanlog = Normal(2.6, 0.2), sdlog = Normal(0.4, 0.15)
    ),
    formula = brms::bf(mu ~ 1, prob ~ group),
    backend = "cmdstanr", chains = 1, iter = 300, warmup = 150,
    refresh = 0, seed = 1
  )
