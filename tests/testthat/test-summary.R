test_that(".ascertainment_adjust shifts the CFR the documented way", {
  cfr <- c(0.05, 0.1, 0.4)
  logit <- stats::qlogis(cfr)

  # r = 1 is a no-op
  expect_equal(
    .ascertainment_adjust(logit, 1), cfr,
    tolerance = testthat_tolerance()
  )

  # r > 1 (fatal cases over-ascertained) lowers the CFR; r < 1 raises it
  expect_true(all(.ascertainment_adjust(logit, 2) < cfr))
  expect_true(all(.ascertainment_adjust(logit, 0.5) > cfr))

  # it is exactly a -log(r) shift on the logit scale
  expect_identical(
    .ascertainment_adjust(logit, 2),
    stats::plogis(logit - log(2))
  )

  # inverse ratios are symmetric on the logit scale
  expect_equal(
    stats::qlogis(.ascertainment_adjust(logit, 3)) +
      stats::qlogis(.ascertainment_adjust(logit, 1 / 3)),
    2 * logit,
    tolerance = testthat_tolerance()
  )
})

test_that("cfrnow_summary() rejects an invalid ascertainment_ratio", {
  stub <- structure(list(family = list(cfrnow = list())), class = "brmsfit")
  for (bad in list(0, -1, NA_real_, Inf, c(1, 2), "1")) {
    expect_error(
      cfrnow_summary(stub, ascertainment_ratio = bad),
      "positive number"
    )
  }
})

test_that("cfrnow_summary() applies the ascertainment correction to a real fit", {
  skip_if_no_cmdstan()

  set.seed(1)
  ll <- simulate_linelist(n = 300, cfr = 0.4, mean = 12.49, sd = 6.66)
  d <- as_epidist_cure_model(ll, obs_time = max(ll$onset_date) - 5)
  fit <- epidist::epidist(as_epidist_cure_model(d),
    prior = lognormal_prior(2.4, 0.2, -0.69, 0.3),
    backend = "cmdstanr", chains = 1, iter = 400, warmup = 200,
    refresh = 0, seed = 1
  )

  base <- cfrnow_summary(fit)
  down <- cfrnow_summary(fit, ascertainment_ratio = 2)
  up <- cfrnow_summary(fit, ascertainment_ratio = 0.5)

  cfr_med <- function(s) s[s$quantity == "prob", "q50"]
  expect_lt(cfr_med(down), cfr_med(base))
  expect_gt(cfr_med(up), cfr_med(base))
  # the default leaves the CFR untouched
  expect_equal(
    cfr_med(cfrnow_summary(fit, ascertainment_ratio = 1)), cfr_med(base),
    tolerance = testthat_tolerance()
  )
  expect_identical(attr(down, "ascertainment_ratio"), 2)

  # the weak-identification flag reflects the fit, not the ascertainment lens
  expect_identical(
    attr(down, "cfr_low_information"),
    attr(base, "cfr_low_information")
  )
  # epidist's delay summaries work without naming the family, and match
  # cfrnow_summary() for an intercept-only delay
  delays <- epidist::delay_summary_draws(fit)
  expect_true(all(c("mean", "sd") %in% names(delays)))
  delay_mean <- base[base$quantity == "delay_mean", "q50"]
  expect_equal(stats::median(delays$mean), delay_mean, tolerance = 1e-6)
})

test_that("post-processing rejects an object that is not a cfrnow fit", {
  msg <- "must be a cfrnow model"
  expect_error(cfrnow_summary(data.frame()), msg)
  # the object is checked before the other arguments
  expect_error(cfrnow_summary(data.frame(), ascertainment_ratio = -1), msg)
  expect_error(cfrnow_prob_death_draws(data.frame()), msg)
  expect_error(cfrnow_incidence_draws(data.frame()), msg)
  expect_error(pp_check_cfr(data.frame()), msg)
})

test_that("cfrnow_cfr_draws() and cfrnow_summary() leave diagnostics to epidist", {
  skip_if_no_cmdstan()

  set.seed(6)
  ll <- simulate_linelist(n = 200, cfr = 0.4, mean = 12.49, sd = 6.66)
  fit <- epidist::epidist(as_epidist_cure_model(ll),
    prior = lognormal_prior(2.4, 0.2, -0.69, 0.3),
    backend = "cmdstanr", chains = 1, iter = 300, warmup = 150,
    refresh = 0, seed = 1
  )
  draws <- cfrnow_cfr_draws(fit, ndraws = 25)
  expect_s3_class(draws, "tbl_df")
  expect_true(all(c(".draw", "quantity", "value") %in% names(draws)))
  expect_identical(length(unique(draws$.draw)), 25L)
  expect_setequal(unique(draws$quantity), c("prob", "delay_mean", "delay_sd"))

  s <- cfrnow_summary(fit)
  expect_false(any(c("rhat", "ess_bulk") %in% names(s)))
  expect_identical(s$quantity, c("prob", "delay_mean", "delay_sd"))
})
