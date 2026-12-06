# Extracted from test-posterior_cumulative_incidence.R:161

# test -------------------------------------------------------------------------
testthat::skip_if_not_installed("cmdstanr")
testthat::skip_if(
    is.null(tryCatch(cmdstanr::cmdstan_version(), error = function(e) NULL)),
    "cmdstan not installed"
  )
set.seed(4)
ll <- simulate_linelist(n = 200, cfr = 0.4, delay = LogNormal(2.4, 0.5))
d <- prepare_cfr_data(ll, obs_time = NULL)
fit <- fit_cfr(d,
    delay = LogNormal(meanlog = Normal(2.4, 0.2), sdlog = Normal(0.5, 0.15)),
    backend = "cmdstanr", chains = 1, iter = 300, warmup = 150,
    refresh = 0, seed = 1
  )
