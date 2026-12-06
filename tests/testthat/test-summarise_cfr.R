test_that(".ascertainment_adjust shifts the CFR the documented way", {
  cfr <- c(0.05, 0.1, 0.4)
  logit <- stats::qlogis(cfr)

  # r = 1 is a no-op
  expect_equal(.ascertainment_adjust(logit, 1), cfr)

  # r > 1 (fatal cases over-ascertained) lowers the CFR; r < 1 raises it
  expect_true(all(.ascertainment_adjust(logit, 2) < cfr))
  expect_true(all(.ascertainment_adjust(logit, 0.5) > cfr))

  # it is exactly a -log(r) shift on the logit scale
  expect_equal(
    .ascertainment_adjust(logit, 2),
    stats::plogis(logit - log(2))
  )

  # inverse ratios are symmetric on the logit scale
  expect_equal(
    stats::qlogis(.ascertainment_adjust(logit, 3)) +
      stats::qlogis(.ascertainment_adjust(logit, 1 / 3)),
    2 * logit
  )
})

test_that("summarise_cfr() rejects an invalid ascertainment_ratio", {
  stub <- structure(list(family = list(cfrnow = list())), class = "brmsfit")
  for (bad in list(0, -1, NA_real_, Inf, c(1, 2), "1")) {
    expect_error(
      summarise_cfr(stub, ascertainment_ratio = bad),
      "positive number"
    )
  }
})

test_that("summarise_cfr() applies the ascertainment correction to a real fit", {
  skip_if_no_cmdstan()

  set.seed(1)
  ll <- simulate_linelist(n = 300, cfr = 0.4, delay = LogNormal(2.4, 0.5))
  d <- as_epidist_cure_model(ll, obs_time = max(ll$onset_date) - 5)
  fit <- epidist::epidist(as_epidist_cure_model(d),
    prior = lognormal_prior(2.4, 0.2, -0.69, 0.3),
    backend = "cmdstanr", chains = 1, iter = 400, warmup = 200,
    refresh = 0, seed = 1
  )

  base <- summarise_cfr(fit)
  down <- summarise_cfr(fit, ascertainment_ratio = 2)
  up <- summarise_cfr(fit, ascertainment_ratio = 0.5)

  cfr_med <- function(s) s[s$quantity == "prob", "q50"]
  expect_lt(cfr_med(down), cfr_med(base))
  expect_gt(cfr_med(up), cfr_med(base))
  # the default leaves the CFR untouched
  expect_equal(cfr_med(summarise_cfr(fit, ascertainment_ratio = 1)), cfr_med(base))
  expect_equal(attr(down, "ascertainment_ratio"), 2)

  # the weak-identification flag reflects the fit, not the ascertainment lens
  expect_equal(
    attr(down, "cfr_low_information"),
    attr(base, "cfr_low_information")
  )
  # epidist's delay summaries work without naming the family, and match
  # summarise_cfr() for an intercept-only delay
  delays <- epidist::delay_summary_draws(fit)
  expect_true(all(c("mean", "sd") %in% names(delays)))
  delay_mean <- base[base$quantity == "delay_mean", "q50"]
  expect_equal(stats::median(delays$mean), delay_mean, tolerance = 1e-6)
})

test_that(".prob_is_grouped detects a grouped prob formula", {
  mk <- function(f) structure(list(formula = f), class = "brmsfit")
  # prob defaults to intercept-only
  expect_false(.prob_is_grouped(mk(brms::bf(mu ~ 1))))
  expect_false(.prob_is_grouped(mk(brms::bf(mu ~ 1, prob ~ 1))))
  expect_true(.prob_is_grouped(mk(brms::bf(mu ~ 1, prob ~ site))))
  expect_true(.prob_is_grouped(mk(brms::bf(mu ~ 1, prob ~ 0 + site))))
  expect_true(.prob_is_grouped(mk(brms::bf(mu ~ 1, prob ~ (1 | site)))))
})

test_that(".delay_summaries reports each family's mean and sd via epidist", {
  dr <- data.frame(
    b_Intercept = c(2.4, 2.0), b_sigma_Intercept = log(c(0.5, 0.3)),
    b_shape_Intercept = log(c(2, 4)),
    b_rmu_Intercept = c(2.8, 3.0), b_rsigma_Intercept = log(c(0.4, 0.6))
  )
  ln <- .delay_summaries(dr, "lognormal")
  expect_equal(ln$mean, exp(c(2.4, 2.0) + c(0.5, 0.3)^2 / 2))
  expect_equal(
    ln$sd, sqrt(exp(c(0.5, 0.3)^2) - 1) * exp(c(2.4, 2.0) + c(0.5, 0.3)^2 / 2)
  )
  # gamma and Weibull use brms' mean parameterisation, so mu is the mean
  gm <- .delay_summaries(dr, "gamma")
  expect_equal(gm$mean, exp(c(2.4, 2.0)))
  expect_equal(gm$sd, exp(c(2.4, 2.0)) / sqrt(c(2, 4)))
  wb <- .delay_summaries(dr, "weibull")
  k <- c(2, 4)
  expect_equal(wb$mean, exp(c(2.4, 2.0)))
  expect_equal(
    wb$sd, exp(c(2.4, 2.0)) * sqrt(gamma(1 + 2 / k) / gamma(1 + 1 / k)^2 - 1)
  )
  # the recovery delay reads its own r-prefixed intercepts
  rec <- .delay_summaries(dr, "lognormal", prefix = "r")
  expect_equal(rec$mean, exp(c(2.8, 3.0) + c(0.4, 0.6)^2 / 2))
  # the summaries are epidist's own
  expect_equal(
    ln$mean,
    epidist::add_summaries(
      data.frame(mu = c(2.4, 2.0), sigma = c(0.5, 0.3)),
      family = "lognormal"
    )$mean
  )
})

test_that("delay summaries match known means and sds for each family", {
  m <- 12
  k <- 2.5
  gamma_sum <- .delay_summaries(
    data.frame(b_Intercept = log(m), b_shape_Intercept = log(k)), "gamma"
  )
  expect_equal(gamma_sum$mean, m)
  expect_equal(gamma_sum$sd, m / sqrt(k))
  weibull_sum <- .delay_summaries(
    data.frame(b_Intercept = log(m), b_shape_Intercept = log(k)), "weibull"
  )
  expect_equal(weibull_sum$mean, m)
  expect_equal(
    weibull_sum$sd, m * sqrt(gamma(1 + 2 / k) / gamma(1 + 1 / k)^2 - 1)
  )
  lognormal_sum <- .delay_summaries(
    data.frame(b_Intercept = 2, b_sigma_Intercept = log(0.5)), "lognormal"
  )
  expect_equal(lognormal_sum$mean, exp(2 + 0.5^2 / 2))
  # the recovery delay reads its own intercepts
  rec <- .delay_summaries(
    data.frame(b_rmu_Intercept = log(m), b_rshape_Intercept = log(k)),
    "gamma", prefix = "r"
  )
  expect_equal(rec$mean, m)
})

test_that("post-processing rejects an object that is not a cfrnow fit", {
  msg <- "must be a cfrnow model"
  expect_error(summarise_cfr(data.frame()), msg)
  # the object is checked before the other arguments
  expect_error(summarise_cfr(data.frame(), ascertainment_ratio = -1), msg)
  expect_error(posterior_prob_death(data.frame()), msg)
  expect_error(posterior_cumulative_incidence(data.frame()), msg)
  expect_error(pp_check_cfr(data.frame()), msg)
})
