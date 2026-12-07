test_that("simulated delays match the requested mean and sd", {
  set.seed(1)
  families <- list(
    brms::lognormal(), stats::Gamma(link = "log"), brms::weibull()
  )
  for (family in families) {
    ll <- simulate_linelist(
      n = 20000, cfr = 1, mean = 12.75, sd = 7, family = family
    )
    d <- as.numeric(ll$death_date - ll$onset_date)
    expect_equal(mean(d), 12.75, tolerance = 0.3)
    expect_equal(sd(d), 7, tolerance = 0.3)
  }
})

test_that("a recovery delay adds recoveries for non-fatal cases only", {
  set.seed(1)
  ll <- simulate_linelist(
    n = 300, cfr = 0.5,
    mean = c(death = 12.75, recovery = 21), sd = c(death = 7, recovery = 9)
  )
  expect_true("recovery_date" %in% names(ll))
  fatal <- !is.na(ll$death_date)
  expect_true(all(is.na(ll$recovery_date[fatal])))
  expect_false(anyNA(ll$recovery_date[!fatal]))
  no_rec <- simulate_linelist(n = 5, mean = 8, sd = 4)
  expect_false("recovery_date" %in% names(no_rec))
})

test_that("the recovery delay can have its own family", {
  set.seed(2)
  ll <- simulate_linelist(
    n = 20000, cfr = 0, mean = c(death = 10, recovery = 20),
    sd = c(death = 5, recovery = 6),
    recovery_family = stats::Gamma(link = "log")
  )
  d <- as.numeric(ll$recovery_date - ll$onset_date)
  expect_equal(mean(d), 20, tolerance = 0.3)
  expect_equal(sd(d), 6, tolerance = 0.3)
})

test_that("simulate_linelist() checks its delays", {
  expect_error(simulate_linelist(n = 5, sd = 4))
  expect_error(simulate_linelist(
    n = 5, mean = 8, sd = 4,
    family = brms::exponential()
  ))
  expect_error(simulate_linelist(
    n = 5, mean = c(death = 8, recovery = 20), sd = 4
  ))
  expect_error(simulate_linelist(n = 5, mean = c(onset = 8), sd = c(onset = 4)))
})

test_that("delays are drawn with primarycensored::rpcens and max_delay", {
  set.seed(3)
  ll <- simulate_linelist(
    n = 2000, cfr = 1, mean = 12, sd = 6, max_delay = 15
  )
  d <- as.numeric(ll$death_date - ll$onset_date)
  expect_lte(max(d), 14)

  set.seed(4)
  got <- .simulate_delay(50, "lognormal", mean = 12, sd = 6)
  set.seed(4)
  log_sd <- sqrt(log(1 + (6 / 12)^2))
  expected <- primarycensored::rpcens(
    50, stats::rlnorm,
    pwindow = 1, swindow = 1, D = Inf,
    meanlog = log(12) - log_sd^2 / 2, sdlog = log_sd
  )
  expect_identical(got, expected)
})
