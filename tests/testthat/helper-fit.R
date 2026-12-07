# Stan compiles and fits are too slow for CRAN, and its Windows toolchain may
# not build them.
skip_if_no_cmdstan <- function() {
  testthat::skip_on_cran()
  testthat::skip_if_not_installed("cmdstanr")
  ok <- tryCatch(
    !is.null(cmdstanr::cmdstan_version()),
    error = function(e) FALSE
  )
  return(testthat::skip_if(!isTRUE(ok), "cmdstan not installed"))
}

# A brms prior on the intercept of a dpar ("" for the delay location mu).
intercept_prior <- function(prior, dpar = "") {
  return(brms::prior_string(prior, class = "Intercept", dpar = dpar))
}

# Priors on a lognormal delay's meanlog and log(sdlog); `prefix = "r"` for the
# recovery delay.
lognormal_prior <- function(meanlog, sd_meanlog, log_sdlog, sd_log_sdlog,
                            prefix = "") {
  mu <- if (nzchar(prefix)) paste0(prefix, "mu") else ""
  prior <- intercept_prior(
    sprintf("normal(%s, %s)", meanlog, sd_meanlog), mu
  ) +
    intercept_prior(
      sprintf("normal(%s, %s)", log_sdlog, sd_log_sdlog),
      paste0(prefix, "sigma")
    )
  return(prior)
}

# Priors on a mean-parameterised (gamma or Weibull) delay's log mean and log
# shape.
mean_shape_prior <- function(log_mean, sd_log_mean, log_shape, sd_log_shape,
                             prefix = "") {
  mu <- if (nzchar(prefix)) paste0(prefix, "mu") else ""
  prior <- intercept_prior(
    sprintf("normal(%s, %s)", log_mean, sd_log_mean), mu
  ) +
    intercept_prior(
      sprintf("normal(%s, %s)", log_shape, sd_log_shape),
      paste0(prefix, "shape")
    )
  return(prior)
}

# The onset-to-death delay prior most fits use.
otd <- lognormal_prior(2.41, 0.2, -0.67, 0.3)

# Shared sampler settings for the (slow) end-to-end fits: one chain, as
# compute is shared.
fit_quick <- function(data, ..., iter = 800, warmup = iter / 2) {
  if (!inherits(data, "epidist_cure_model")) {
    data <- as_epidist_cure_model(data)
  }
  fit <- epidist::epidist(data,
    backend = "cmdstanr", chains = 1, iter = iter, warmup = warmup,
    refresh = 0, seed = 1, ...
  )
  return(fit)
}

# Number of cases with an outcome code in the model data.
n_outcome <- function(cure, code) sum(cure$n[cure$outcome == code])
