# The pointwise log-likelihood of the cure family against an R reference
# built from primarycensored's R functions, and against the log density of a
# fit.

# A minimal `brmsprep` with fixed dpar draws (one value per draw), as the
# family's methods see it.
fake_prep <- function(data, dpars, meta) {
  prep <- structure(list(
    family = list(cfrnow = meta), data = data, dpars = dpars,
    ndraws = length(dpars[[1]])
  ), class = "brmsprep")
  return(prep)
}

cure_meta <- function(family = "lognormal", use_recovery = FALSE,
                      loss = "none", delay_max = Inf, recovery_max = Inf,
                      primary = "uniform") {
  parts <- .loss_parts(loss)
  meta <- list(
    family = family, use_recovery = use_recovery,
    recovery_family = if (use_recovery) "lognormal" else NA_character_,
    delay_max = delay_max, recovery_max = recovery_max,
    loss_parts = parts, loss_dpars = unique(setdiff(unlist(parts), "0")),
    primary = primary
  )
  return(meta)
}

cure_data <- function(y, outcome, pwindow, swindow, n) {
  d <- list(
    Y = y, vreal1 = outcome, vreal2 = pwindow, vreal3 = swindow,
    weights = n
  )
  return(lapply(d, rep_len, length(y)))
}

loglik_rows <- function(prep) {
  ll <- vapply(
    seq_along(prep$data$Y), .cfr_log_lik,
    numeric(prep$ndraws),
    prep = prep
  )
  return(ll)
}

# primarycensored's R functions recycle the parameters to the length of `x`,
# so the reference evaluates one draw at a time.
by_draw <- function(fun, ...) {
  pars <- list(...)
  values <- vapply(seq_along(pars[[1]]), function(s) {
    return(do.call(fun, lapply(pars, `[`, s)))
  }, numeric(1))
  return(values)
}

ref_pmf <- function(y, pdist, pwindow, D = Inf, ...) {
  pmf <- by_draw(function(...) {
    return(primarycensored::dprimarycensored(
      y, pdist,
      pwindow = pwindow, swindow = 1, D = D, ...
    ))
  }, ...)
  return(pmf)
}

ref_cdf <- function(y, pdist, pwindow, D = Inf, ...) {
  cdf <- by_draw(function(...) {
    return(primarycensored::pprimarycensored(
      y, pdist,
      pwindow = pwindow, D = D, ...
    ))
  }, ...)
  return(cdf)
}

test_that("the death-only log_lik matches an R reference", {
  mu <- c(2.2, 2.0)
  sigma <- c(0.6, 0.5)
  prob <- c(0.3, 0.45)
  d <- cure_data(
    y = c(4, 9, 25, 3, 12), outcome = c(1, 1, 0, 3, 0),
    pwindow = c(1, 3, 1, 1, 2), swindow = 1, n = c(2, 1, 5, 3, 1)
  )
  prep <- fake_prep(
    d, list(mu = mu, sigma = sigma, prob = prob), cure_meta()
  )
  ll <- loglik_rows(prep)
  expect_identical(dim(ll), c(2L, 5L))
  pmf <- function(y, pw) {
    return(ref_pmf(y, stats::plnorm, pw, meanlog = mu, sdlog = sigma))
  }
  cdf <- function(y, pw) {
    return(ref_cdf(y, stats::plnorm, pw, meanlog = mu, sdlog = sigma))
  }
  expect_equal(ll[, 1], 2 * (log(prob) + log(pmf(4, 1))), tolerance = 1e-10)
  expect_equal(ll[, 2], log(prob) + log(pmf(9, 3)), tolerance = 1e-10)
  expect_equal(
    ll[, 3], 5 * log1p(-prob * cdf(25, 1)),
    tolerance = 1e-10
  )
  expect_equal(ll[, 4], 3 * log1p(-prob), tolerance = 1e-10)
  expect_equal(ll[, 5], log1p(-prob * cdf(12, 2)), tolerance = 1e-10)
})

test_that("a gamma delay with a max uses its native parameters", {
  mu <- c(10, 12)
  shape <- c(2, 3)
  prob <- c(0.3, 0.45)
  d <- cure_data(
    y = c(4, 9), outcome = c(1, 0), pwindow = 1, swindow = 1, n = 1
  )
  prep <- fake_prep(
    d, list(mu = mu, shape = shape, prob = prob),
    cure_meta("gamma", delay_max = 30)
  )
  ll <- loglik_rows(prep)
  pmf <- ref_pmf(
    4, stats::pgamma, 1,
    D = 30, shape = shape, rate = shape / mu
  )
  cdf <- ref_cdf(
    9, stats::pgamma, 1,
    D = 30, shape = shape, rate = shape / mu
  )
  expect_equal(ll[, 1], log(prob) + log(pmf), tolerance = 1e-10)
  expect_equal(ll[, 2], log1p(-prob * cdf), tolerance = 1e-10)
})

test_that("an exponential growth primary enters the log_lik", {
  mu <- c(2.2, 2.0)
  sigma <- c(0.6, 0.5)
  prob <- c(0.3, 0.45)
  pgrowth <- c(0.2, -0.1)
  d <- cure_data(
    y = c(4, 12), outcome = c(1, 0), pwindow = 1, swindow = 1, n = 1
  )
  prep <- fake_prep(
    d, list(mu = mu, sigma = sigma, prob = prob, pgrowth = pgrowth),
    cure_meta(primary = "expgrowth")
  )
  ll <- loglik_rows(prep)
  pmf <- by_draw(function(meanlog, sdlog, r) {
    return(primarycensored::dprimarycensored(4, stats::plnorm,
      pwindow = 1, swindow = 1, dprimary = primarycensored::dexpgrowth,
      dprimary_args = list(r = r), meanlog = meanlog, sdlog = sdlog
    ))
  }, mu, sigma, pgrowth)
  cdf <- by_draw(function(meanlog, sdlog, r) {
    return(primarycensored::pprimarycensored(12, stats::plnorm,
      pwindow = 1, dprimary = primarycensored::dexpgrowth,
      dprimary_args = list(r = r), meanlog = meanlog, sdlog = sdlog
    ))
  }, mu, sigma, pgrowth)
  expect_equal(ll[, 1], log(prob) + log(pmf), tolerance = 1e-10)
  expect_equal(ll[, 2], log1p(-prob * cdf), tolerance = 1e-10)
})

test_that("the two-outcome log_lik with loss matches an R reference", {
  mu <- c(2.2, 2.0)
  sigma <- c(0.6, 0.5)
  rmu <- c(2.8, 2.6)
  rsigma <- c(0.4, 0.5)
  prob <- c(0.3, 0.45)
  loss <- c(0.15, 0.05)
  d <- cure_data(
    y = c(6, 14, 3, 40, 2), outcome = c(1, 2, 3, 0, 0),
    pwindow = 1, swindow = 1, n = c(2, 3, 1, 4, 1)
  )
  prep <- fake_prep(
    d,
    list(
      mu = mu, sigma = sigma, prob = prob, rmu = rmu, rsigma = rsigma,
      loss = loss
    ),
    cure_meta(use_recovery = TRUE, loss = "shared")
  )
  ll <- loglik_rows(prep)
  pmf <- function(y, ml, sl) {
    return(ref_pmf(y, stats::plnorm, 1, meanlog = ml, sdlog = sl))
  }
  surv <- function(y, ml, sl) {
    return(1 - ref_cdf(y, stats::plnorm, 1, meanlog = ml, sdlog = sl))
  }
  kept <- log1p(-loss)
  expect_equal(
    ll[, 1], 2 * (kept + log(prob) + log(pmf(6, mu, sigma))),
    tolerance = 1e-10
  )
  expect_equal(
    ll[, 2], 3 * (kept + log1p(-prob) + log(pmf(14, rmu, rsigma))),
    tolerance = 1e-10
  )
  expect_equal(ll[, 3], kept + log1p(-prob), tolerance = 1e-10)
  unresolved <- function(y) {
    return(log(loss + (1 - loss) * (
      prob * surv(y, mu, sigma) + (1 - prob) * surv(y, rmu, rsigma)
    )))
  }
  expect_equal(ll[, 4], 4 * unresolved(40), tolerance = 1e-10)
  expect_equal(ll[, 5], unresolved(2), tolerance = 1e-10)
})

test_that("posterior_predict stops and points to pp_check_cfr()", {
  d <- cure_data(y = 4, outcome = 1, pwindow = 1, swindow = 1, n = 1)
  prep <- fake_prep(
    d, list(mu = 2, sigma = 0.5, prob = 0.3), cure_meta()
  )
  expect_error(.cfr_posterior_predict(1, prep), "pp_check_cfr()", fixed = TRUE)
})

# The sum of the pointwise log-likelihood over rows, per draw, against the
# log density Stan sampled from less its log prior. Every parameter of these
# fits is unconstrained, so the log density has no Jacobian terms.
expect_loglik_matches_stan <- function(fit) {
  ll <- brms::log_lik(fit)
  expect_false(anyNA(ll))
  expect_identical(
    dim(ll), as.integer(c(brms::ndraws(fit), nrow(fit$data)))
  )
  draws <- posterior::as_draws_df(fit, variable = c("lp__", "lprior"))
  expect_lt(max(abs(rowSums(ll) - (draws$lp__ - draws$lprior))), 1e-6)
  return(expect_error(
    brms::posterior_predict(fit), "pp_check_cfr()",
    fixed = TRUE
  ))
}

test_that("log_lik of a death-only fit sums to its Stan likelihood", {
  skip_if_no_cmdstan()
  set.seed(21)
  ll <- simulate_linelist(n = 300, cfr = 0.4, mean = 12.49, sd = 6.66)
  d <- as_epidist_cure_model(ll, obs_time = max(ll$onset_date) - 5)
  fit <- fit_quick(d, prior = otd, iter = 200, sig_figs = 18)
  expect_loglik_matches_stan(fit)
  loo <- suppressWarnings(brms::loo(fit))
  expect_true(is.finite(loo$estimates["elpd_loo", "Estimate"]))
})

test_that("log_lik of a two-outcome fit with loss sums to its likelihood", {
  skip_if_no_cmdstan()
  set.seed(22)
  ll <- simulate_linelist(
    n = 300,
    cfr = 0.4,
    mean = c(death = 8.37, recovery = 14.59),
    sd = c(death = 4.46, recovery = 6.08)
  )
  lost <- stats::runif(nrow(ll)) < 0.2
  ll$death_date[lost] <- NA
  ll$recovery_date[lost] <- NA
  d <- as_epidist_cure_model(ll, obs_time = max(ll$onset_date) - 5)
  fit <- fit_quick(as_epidist_cure_model(d, loss = "shared"),
    prior = lognormal_prior(2.0, 0.2, -0.69, 0.3) +
      lognormal_prior(2.6, 0.2, -0.92, 0.375, prefix = "r"),
    iter = 200, sig_figs = 18
  )
  expect_loglik_matches_stan(fit)
})

test_that("log_lik of a fit with a growing primary sums to its likelihood", {
  skip_if_no_cmdstan()
  set.seed(23)
  ll <- simulate_linelist(n = 300, cfr = 0.4, mean = 12.49, sd = 6.66)
  d <- as_epidist_cure_model(
    ll,
    obs_time = max(ll$onset_date) - 5, primary = "expgrowth"
  )
  fit <- fit_quick(d,
    prior = otd + intercept_prior("normal(0, 0.25)", "pgrowth"),
    iter = 200, sig_figs = 18
  )
  expect_loglik_matches_stan(fit)
})
