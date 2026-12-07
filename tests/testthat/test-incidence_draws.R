test_that("cfrnow_incidence_draws rejects objects that are not cfrnow fits", {
  expect_error(cfrnow_incidence_draws(1), "cfrnow model")
})

test_that(".daily_hazards divides each day's incidence by the cases at risk", {
  eval_times <- 0:2
  inc <- list(
    death = array(c(0, 0.2, 0.3), c(1, 1, 3)),
    recovery = array(c(0, 0.1, 0.4), c(1, 1, 3))
  )
  cs <- .daily_hazards(inc, eval_times, 0:1, "hazard")
  expect_equal(
    as.vector(cs$death), c(0.2 / 1, 0.1 / 0.7),
    tolerance = testthat_tolerance()
  )
  expect_equal(
    as.vector(cs$recovery), c(0.1 / 1, 0.3 / 0.7),
    tolerance = testthat_tolerance()
  )

  sub <- .daily_hazards(inc, eval_times, 0:1, "subdistribution_hazard")
  expect_equal(
    as.vector(sub$death), c(0.2 / 1, 0.1 / 0.8),
    tolerance = testthat_tolerance()
  )
  expect_equal(
    as.vector(sub$recovery), c(0.1 / 1, 0.3 / 0.9),
    tolerance = testthat_tolerance()
  )
})

test_that(".daily_hazards gives NA once every case has resolved", {
  inc <- list(
    death = array(c(0.4, 0.4), c(1, 1, 2)),
    recovery = array(c(0.6, 0.6), c(1, 1, 2))
  )
  expect_true(is.na(.daily_hazards(inc, 0:1, 0, "hazard")$death[1]))
})

test_that(".covariate_patterns keeps one row per distinct pattern", {
  fit <- list(data = data.frame(
    y = 1:4, outcome = 0, pwindow = 1, swindow = 1,
    group = c("a", "b", "a", "b"), sex = c("f", "f", "f", "m"),
    stringsAsFactors = FALSE
  ))
  expect_identical(
    .covariate_patterns(fit),
    data.frame(
      group = c("a", "b", "b"), sex = c("f", "f", "m"),
      stringsAsFactors = FALSE
    )
  )
  no_covariates <- .covariate_patterns(list(data = fit$data[, 1:4]))
  expect_identical(dim(no_covariates), c(1L, 0L))
})

test_that(".with_addition_terms fills only the missing response variables", {
  nd <- .with_addition_terms(
    data.frame(group = "a", pwindow = 2, stringsAsFactors = FALSE)
  )
  expect_identical(nd$pwindow, 2)
  expect_identical(nd$outcome, .CURE_CENSORED)
  expect_true(all(c("y", "swindow") %in% names(nd)))
})

test_that("cfrnow_incidence_draws is consistent with prob and the hazards", {
  skip_if_no_cmdstan()

  set.seed(3)
  ll <- simulate_linelist(
    n = 400,
    cfr = 0.4,
    mean = c(death = 12.49, recovery = 14.59),
    sd = c(death = 6.66, recovery = 6.08)
  )
  ll$group <- sample(c("a", "b"), nrow(ll), replace = TRUE)
  d <- as_epidist_cure_model(ll, obs_time = NULL)
  fit <- epidist::epidist(as_epidist_cure_model(d),
    prior = lognormal_prior(2.4, 0.2, -0.69, 0.3) +
      lognormal_prior(2.6, 0.2, -0.92, 0.375, prefix = "r"),
    formula = brms::bf(mu ~ 1, prob ~ group),
    backend = "cmdstanr", chains = 1, iter = 300, warmup = 150,
    refresh = 0, seed = 1
  )
  groups <- data.frame(group = c("a", "b"), stringsAsFactors = FALSE)
  times <- 0:60

  ci <- cfrnow_incidence_draws(fit, groups, times = times)
  # newdata's columns first, then epidist's draw columns
  expect_named(ci, c(
    "group", ".row", ".chain", ".iteration", ".draw", "time", "outcome",
    "value"
  ))
  ndraws <- posterior::ndraws(fit)
  expect_identical(nrow(ci), as.integer(ndraws * 2 * length(times) * 2))

  death <- ci[ci$outcome == "death", ]
  recovery <- ci[ci$outcome == "recovery", ]
  # starts at 0, never decreases, and tends to prob (and 1 - prob) far out
  expect_true(all(death$value[death$time == 0] < 1e-6))
  ordered <- death[order(death$.draw, death$.row, death$time), ]
  steps <- diff(ordered$value)[diff(ordered$time) == 1]
  expect_true(all(steps >= -1e-12))
  prob <- brms::posterior_linpred(fit,
    newdata = .with_addition_terms(groups), dpar = "prob", transform = TRUE
  )
  far_death <- death[death$time == 60, ]
  far_recovery <- recovery[recovery$time == 60, ]
  expect_equal(far_death$value, as.vector(prob), tolerance = 1e-3)
  expect_equal(far_death$value + far_recovery$value,
    rep(1, nrow(far_death)),
    tolerance = 1e-3
  )

  # the cause-specific hazards rebuild the cumulative incidence day by day
  h <- cfrnow_incidence_draws(fit, groups,
    times = 0:9, type = "hazard"
  )
  pick <- function(x, out, t) x$value[x$outcome == out & x$time == t]
  at_risk <- 1
  inc_death <- 0
  for (t in 0:9) {
    inc_death <- inc_death + at_risk * pick(h, "death", t)
    at_risk <- at_risk * (1 - pick(h, "death", t) - pick(h, "recovery", t))
    expect_equal(
      inc_death, pick(ci, "death", t + 1),
      tolerance = testthat_tolerance()
    )
  }

  # by default, one curve per distinct covariate pattern in the fitted data
  expect_identical(
    sort(unique(cfrnow_incidence_draws(fit, times = 5)$.row)), 1:2
  )

  # covariates only, no response columns, is enough for newdata
  expect_no_error(
    cfrnow_incidence_draws(
      fit, data.frame(group = "a", stringsAsFactors = FALSE),
      times = 5
    )
  )
})

test_that("cfrnow_incidence_draws gives deaths only without recoveries", {
  skip_if_no_cmdstan()

  set.seed(4)
  ll <- simulate_linelist(n = 200, cfr = 0.4, mean = 12.49, sd = 6.66)
  d <- as_epidist_cure_model(ll, obs_time = NULL)
  fit <- epidist::epidist(as_epidist_cure_model(d),
    prior = lognormal_prior(2.4, 0.2, -0.69, 0.3),
    backend = "cmdstanr", chains = 1, iter = 300, warmup = 150,
    refresh = 0, seed = 1
  )
  nd <- fit$data[1, ]
  cs <- cfrnow_incidence_draws(fit, nd, times = 0:5, type = "hazard")
  sub <- cfrnow_incidence_draws(fit, nd,
    times = 0:5,
    type = "subdistribution_hazard"
  )
  expect_identical(unique(cs$outcome), "death")
  expect_identical(cs$value, sub$value)
})

test_that("cfrnow_incidence_draws() takes ndraws", {
  skip_if_no_cmdstan()

  set.seed(7)
  ll <- simulate_linelist(n = 200, cfr = 0.4, mean = 12.49, sd = 6.66)
  fit <- epidist::epidist(as_epidist_cure_model(ll),
    prior = lognormal_prior(2.4, 0.2, -0.69, 0.3),
    backend = "cmdstanr", chains = 1, iter = 300, warmup = 150,
    refresh = 0, seed = 1
  )
  inc <- cfrnow_incidence_draws(fit, times = 0:5, ndraws = 15)
  expect_length(unique(inc$.draw), 15L)
})
