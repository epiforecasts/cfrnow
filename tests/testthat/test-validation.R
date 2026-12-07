# Input-validation guards and pure-R helpers. None of these need CmdStan, so
# they run everywhere and exercise the error paths taken before the sampler.

test_that("as_epidist_cure_model needs the model columns", {
  expect_error(
    as_epidist_cure_model(data.frame(x = 1)),
    "y|outcome|pwindow|swindow"
  )
})

test_that("as_epidist_cure_model builds cure rows from a line list", {
  ll <- data.frame(
    onset_date = as.Date("2026-01-01") + c(0, 1, 2),
    death_date = as.Date(c("2026-01-05", "2026-01-20", NA))
  )
  cure <- as_epidist_cure_model(ll, obs_time = as.Date("2026-01-10"))
  expect_s3_class(cure, "epidist_cure_model")
  expect_false(attr(cure, "use_recovery"))
  # one observed death; the later death and the survivor are unresolved
  expect_identical(cure$outcome, c(1, 0, 0))
  expect_error(
    as_epidist_cure_model(cure, obs_time = as.Date("2026-01-10")),
    "apply to a line list"
  )
})

test_that("recovery dates give timed-recovery rows flagged as two-outcome", {
  ll <- data.frame(
    onset_date = as.Date("2026-01-01") + c(0, 1, 2),
    death_date = as.Date(c("2026-01-05", NA, NA)),
    recovery_date = as.Date(c(NA, "2026-01-08", NA))
  )
  cure <- as_epidist_cure_model(ll, obs_time = as.Date("2026-01-10"))
  expect_true(attr(cure, "use_recovery"))
  expect_identical(cure$outcome, c(1, 2, 0))
})

test_that("naive_cfr is deaths over cases, and NA when there are no cases", {
  expect_equal(naive_cfr(3, 10), 0.3)
  expect_true(is.na(naive_cfr(0, 0)))
})

test_that(".prob_prior_sd reads a normal prob prior and is NA otherwise", {
  expect_true(is.na(.prob_prior_sd(brms::set_prior("beta(1, 1)", class = "b"))))
  s <- .prob_prior_sd(
    brms::prior_string("normal(0, 1.7)", class = "Intercept", dpar = "prob")
  )
  # the prior sd on the probability scale
  expect_true(is.finite(s))
  expect_gt(s, 0)
  expect_lt(s, 0.5)
})

test_that("simulate_linelist requires a delay", {
  expect_error(simulate_linelist(n = 5), "mean")
})

test_that("a line list needs onset_date and death_date columns", {
  expect_error(
    as_epidist_cure_model(data.frame(death_date = as.Date("2026-01-05"))),
    "onset_date"
  )
  expect_error(
    as_epidist_cure_model(data.frame(onset_date = as.Date("2026-01-01"))),
    "death_date"
  )
})

test_that("post-processing rejects objects that are not cfrnow fits", {
  expect_error(cfrnow_summary(1), "cfrnow model")
  expect_error(cfrnow_prob_death_draws(1), "cfrnow model")
  stub <- structure(list(family = brms::lognormal()), class = "brmsfit")
  expect_error(cfrnow_summary(stub), "cfrnow model")
})

test_that("as_epidist_cure_model rejects data outside a bounded delay", {
  cases <- data.frame(
    y = c(5L, 40L, 10L, 90L),
    outcome = c(.CURE_DEATH, .CURE_DEATH, .CURE_RECOVERY, .CURE_CENSORED),
    pwindow = 1, swindow = 1
  )
  expect_s3_class(as_epidist_cure_model(cases), "epidist_cure_model")
  expect_error(
    as_epidist_cure_model(cases, max_delay = c(death = 30)),
    "1 death(s)",
    fixed = TRUE
  )
  expect_error(
    as_epidist_cure_model(cases, max_delay = c(recovery = 5)),
    "1 recovery(ies)",
    fixed = TRUE
  )

  # a delay whose secondary window closes past the bound is rejected too: the
  # 40-day death needs a max of 41, and a wider secondary window needs more
  expect_s3_class(
    as_epidist_cure_model(cases, max_delay = c(death = 41, recovery = 95)),
    "epidist_cure_model"
  )
  expect_error(
    as_epidist_cure_model(cases, max_delay = c(death = 40, recovery = 95)),
    "1 death(s)",
    fixed = TRUE
  )
  wide <- cases
  wide$swindow <- 2
  expect_error(
    as_epidist_cure_model(wide, max_delay = c(death = 41, recovery = 95)),
    "1 death(s)",
    fixed = TRUE
  )

  # a censored case beyond every bound cannot resolve in a two-outcome fit
  expect_error(
    as_epidist_cure_model(cases, max_delay = c(death = 60, recovery = 60)),
    "still unresolved"
  )
  # death-only: an unresolved case is simply a survivor, whatever its follow-up
  death_only <- cases[cases$outcome != .CURE_RECOVERY, ]
  expect_s3_class(
    as_epidist_cure_model(death_only, max_delay = c(death = 60)),
    "epidist_cure_model"
  )
})

test_that("loss needs unresolved cases and timed recoveries", {
  resolved <- data.frame(
    y = c(5L, 0L, 8L), outcome = c(.CURE_DEATH, .CURE_RESOLVED, .CURE_RECOVERY),
    pwindow = 1, swindow = 1
  )
  expect_error(
    as_epidist_cure_model(resolved, loss = "shared"), "still unresolved"
  )

  censored <- data.frame(
    y = c(5L, 20L, 8L),
    outcome = c(.CURE_DEATH, .CURE_CENSORED, .CURE_RECOVERY),
    pwindow = 1, swindow = 1
  )
  shared <- as_epidist_cure_model(censored, loss = "shared")
  expect_identical(attr(shared, "loss_dpars"), "loss")
  one_sided <- as_epidist_cure_model(censored, loss = "recovery")
  expect_identical(attr(one_sided, "loss_dpars"), "rloss")
  expect_identical(attr(one_sided, "loss_parts")$death, "0")

  expect_error(
    as_epidist_cure_model(censored[1:2, ], loss = "shared"),
    "recorded recoveries"
  )
  # both halves estimated: the data cannot say which outcome goes missing
  expect_warning(
    as_epidist_cure_model(censored, loss = "both"), "cannot tell apart"
  )
  expect_error(as_epidist_cure_model(censored, loss = "some"), "should be one")
})

test_that("a bounded recorded delay is rejected even when loss is modelled", {
  cases <- data.frame(
    y = c(5L, 40L, 90L, 8L),
    outcome = c(.CURE_DEATH, .CURE_DEATH, .CURE_CENSORED, .CURE_RECOVERY),
    pwindow = 1, swindow = 1
  )
  # being lost explains a case that outlives the bound with no outcome, but
  # never a death recorded past it
  expect_error(
    as_epidist_cure_model(cases, loss = "shared", max_delay = c(death = 30)),
    "1 death(s)",
    fixed = TRUE
  )
  expect_error(
    as_epidist_cure_model(cases, max_delay = c(death = 41, recovery = 41)),
    "still unresolved"
  )
  expect_s3_class(
    as_epidist_cure_model(cases,
      loss = "shared", max_delay = c(death = 41, recovery = 41)
    ),
    "epidist_cure_model"
  )
})

test_that(".prob_prior_sd is exact and leaves the random seed alone", {
  prior <- brms::prior_string(
    "normal(0, 1.7)",
    class = "Intercept", dpar = "prob"
  )
  set.seed(1)
  before <- .Random.seed
  s1 <- .prob_prior_sd(prior)
  expect_identical(.Random.seed, before)
  expect_identical(.prob_prior_sd(prior), s1)
})

test_that("assert_epidist() rejects bad windows and counts", {
  d <- data.frame(y = 5L, outcome = 1, pwindow = 1, swindow = 1, n = 1L)
  d <- structure(d, class = c("epidist_cure_model", "data.frame"))
  expect_null(assert_epidist(d))
  bad <- d
  bad$pwindow <- -1
  expect_error(assert_epidist(bad))
  bad <- d
  bad$n <- NA
  expect_error(assert_epidist(bad))
})

test_that("as_epidist_cure_model() validates its result", {
  d <- data.frame(y = c(5L, -1L), outcome = 1, pwindow = 1, swindow = 1)
  expect_error(as_epidist_cure_model(d))
})
