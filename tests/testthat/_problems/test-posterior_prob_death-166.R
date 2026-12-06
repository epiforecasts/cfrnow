# Extracted from test-posterior_prob_death.R:166

# test -------------------------------------------------------------------------
testthat::skip_if_not_installed("cmdstanr")
testthat::skip_if(
    is.null(tryCatch(cmdstanr::cmdstan_version(), error = function(e) NULL)),
    "cmdstan not installed"
  )
set.seed(2)
ll <- simulate_linelist(
    n = 600, cfr = 0.4, onset_days = 40, delay = LogNormal(2.4, 0.5)
  )
d <- prepare_cfr_data(ll, obs_time = max(ll$onset_date) - 2)
fit <- fit_cfr(d,
    delay = LogNormal(meanlog = Normal(2.4, 0.2), sdlog = Normal(0.5, 0.15)),
    backend = "cmdstanr", chains = 1, iter = 400, warmup = 200,
    refresh = 0, seed = 1
  )
