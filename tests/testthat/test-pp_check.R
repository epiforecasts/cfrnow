test_that("pp_check_cfr rejects objects that are not cfrnow fits", {
  expect_error(pp_check_cfr(1), "cfrnow model")
  expect_error(
    pp_check_cfr(structure(list(), class = "brmsfit")),
    "cfrnow model"
  )
})

test_that("pp_check() dispatches a cfrnow fit to pp_check_cfr() before brms", {
  local_mocked_bindings(pp_check_cfr = function(object, ...) list(...))
  family <- structure(
    list(cfrnow = list()),
    class = c("cfrnow_family", "customfamily", "brmsfamily", "family")
  )
  fit <- structure(
    list(family = family),
    class = c("epidist_fit", "brmsfit")
  )
  expect_identical(brms::pp_check(fit, type = "delay"), list(type = "delay"))

  # an epidist fit of another model goes on to brms's method
  other <- structure(
    list(family = brms::lognormal()),
    class = c("epidist_fit", "brmsfit")
  )
  called <- tryCatch(brms::pp_check(other), error = function(e) "brms")
  expect_false(identical(called, list()))
})

test_that(".cfr_ppc_stats counts deaths and replays truncation", {
  set.seed(1)
  nd <- 20
  n <- 50
  loc <- matrix(2.4, nd, n) # meanlog
  sc <- matrix(0.5, nd, n) # sdlog
  obs <- list(
    deaths = 30L, recoveries = NA_integer_, death_delays = c(5, 8, 12)
  )

  # every case fatal, no truncation: each draw yields n observed deaths
  all_fatal <- .cfr_ppc_stats(
    matrix(1, nd, n), loc, sc, rep(Inf, n), "lognormal",
    FALSE, NULL, NULL, NULL, obs
  )
  expect_identical(nrow(all_fatal$counts), as.integer(nd))
  expect_true(all(all_fatal$counts$n == n))
  expect_identical(all_fatal$observed_counts$n, 30L)
  expect_identical(nrow(all_fatal$observed_delays), 3L)

  # no fatal cases: no observed deaths anywhere
  none_fatal <- .cfr_ppc_stats(
    matrix(0, nd, n), loc, sc, rep(Inf, n), "lognormal",
    FALSE, NULL, NULL, NULL, obs
  )
  expect_true(all(none_fatal$counts$n == 0))
  expect_identical(nrow(none_fatal$delays), 0L)

  # a one-day horizon truncates almost every (long-delay) death away
  truncated <- .cfr_ppc_stats(
    matrix(1, nd, n), loc, sc, rep(1, n), "lognormal",
    FALSE, NULL, NULL, NULL, obs
  )
  expect_lt(mean(truncated$counts$n), n)
})

test_that(".cfr_ppc_stats draws weibull delays from a weibull, not a gamma", {
  set.seed(4)
  nd <- 200
  n <- 200
  shape <- 2
  loc <- matrix(10, nd, n) # brms weibull mu: the mean delay
  sc <- matrix(shape, nd, n)
  obs <- list(deaths = 1L, recoveries = NA_integer_, death_delays = 5)

  reps <- .cfr_ppc_stats(
    matrix(1, nd, n), loc, sc, rep(Inf, n), "weibull",
    FALSE, NULL, NULL, NULL, obs
  )

  weibull_sd <- 10 * sqrt(gamma(1 + 2 / shape) / gamma(1 + 1 / shape)^2 - 1)
  gamma_sd <- 10 / sqrt(shape) # shape/rate^2 with rate = shape / loc

  observed_sd <- stats::sd(reps$delays$delay)
  expect_equal(observed_sd, weibull_sd, tolerance = 0.1)
  expect_gt(abs(observed_sd - gamma_sd), 0.3)
})

test_that(".cfr_ppc_stats handles gamma delays and the recovery branch", {
  set.seed(2)
  nd <- 15
  n <- 40
  gamma_all <- .cfr_ppc_stats(
    matrix(1, nd, n), matrix(10, nd, n), matrix(3, nd, n), rep(Inf, n),
    "gamma", FALSE, NULL, NULL, NULL,
    list(deaths = 5L, recoveries = NA_integer_, death_delays = 1:3)
  )
  expect_true(all(gamma_all$counts$n == n))

  two_outcome <- .cfr_ppc_stats(
    matrix(0.5, nd, n), matrix(2.4, nd, n), matrix(0.5, nd, n), rep(Inf, n),
    "lognormal", TRUE,
    matrix(2.0, nd, n), matrix(0.4, nd, n), "lognormal",
    list(deaths = 20L, recoveries = 10L, death_delays = 1:4)
  )
  expect_setequal(unique(two_outcome$counts$outcome), c("deaths", "recoveries"))
  expect_setequal(
    two_outcome$observed_counts$outcome, c("deaths", "recoveries")
  )
})

test_that(".cfr_ppc_stats draws each family from its own mu-form", {
  set.seed(4)
  nd <- 40
  n <- 500
  moments_of <- function(family, loc, sc) {
    reps <- .cfr_ppc_stats(
      matrix(1, nd, n), matrix(loc, nd, n), matrix(sc, nd, n), rep(Inf, n),
      family, FALSE, NULL, NULL, NULL,
      list(deaths = 1L, recoveries = NA_integer_, death_delays = 1)
    )
    return(c(mean(reps$delays$delay), stats::sd(reps$delays$delay)))
  }
  # gamma and weibull take mu as the delay's mean; lognormal takes the meanlog.
  # The sd is what tells the families apart: all three share the mean here, so
  # drawing from the wrong one would still pass on the mean alone.
  cv_weibull <- sqrt(gamma(1 + 2 / 1.5) / gamma(1 + 1 / 1.5)^2 - 1)
  expect_equal(
    moments_of("weibull", 12, 1.5), c(12, 12 * cv_weibull),
    tolerance = 0.05
  )
  expect_equal(
    moments_of("gamma", 12, 1.5), c(12, 12 / sqrt(1.5)),
    tolerance = 0.05
  )
  lnorm_mean <- 12 * exp(0.3^2 / 2)
  expect_equal(
    moments_of("lognormal", log(12), 0.3),
    c(lnorm_mean, lnorm_mean * sqrt(exp(0.3^2) - 1)),
    tolerance = 0.05
  )

  expect_error(
    .cfr_ppc_stats(
      matrix(1, 2, 2), matrix(1, 2, 2), matrix(1, 2, 2), rep(Inf, 2),
      "exponential", FALSE, NULL, NULL, NULL,
      list(deaths = 1L, recoveries = NA_integer_, death_delays = 1)
    ),
    "lognormal, gamma and weibull"
  )
})

test_that("the ppc plot helpers return ggplots", {
  skip_if_not_installed("ggplot2")
  set.seed(3)
  reps <- .cfr_ppc_stats(
    matrix(0.4, 20, 50), matrix(2.4, 20, 50), matrix(0.5, 20, 50),
    rep(30, 50), "lognormal", FALSE, NULL, NULL, NULL,
    list(deaths = 15L, recoveries = NA_integer_, death_delays = c(5, 8, 12, 15))
  )
  expect_s3_class(.cfr_ppc_counts_plot(reps), "ggplot")
  expect_s3_class(.cfr_ppc_delay_plot(reps), "ggplot")
})

test_that("the ppc plots use epidist's theme and palette", {
  skip_if_not_installed("ggplot2")
  set.seed(3)
  reps <- .cfr_ppc_stats(
    matrix(0.4, 20, 50), matrix(2.4, 20, 50), matrix(0.5, 20, 50),
    rep(30, 50), "lognormal", FALSE, NULL, NULL, NULL,
    list(deaths = 15L, recoveries = NA_integer_, death_delays = c(5, 8, 12, 15))
  )
  counts <- .cfr_ppc_counts_plot(reps)
  delay <- .cfr_ppc_delay_plot(reps)
  theme <- epidist::theme_epidist()
  expect_identical(counts$theme$legend.position, theme$legend.position)
  expect_identical(delay$theme$legend.position, theme$legend.position)
  expect_identical(
    counts$layers[[1]]$aes_params$fill, epidist::epidist_palette()[1]
  )
  expect_identical(
    delay$layers[[1]]$aes_params$colour, epidist::epidist_palette()[1]
  )
})

test_that("pp_check_cfr returns ggplots and reproduces the death count", {
  skip_if_no_cmdstan()
  testthat::skip_if_not_installed("ggplot2")

  set.seed(1)
  ll <- simulate_linelist(n = 300, cfr = 0.4, mean = 12.49, sd = 6.66)
  d <- as_epidist_cure_model(ll, obs_time = max(ll$onset_date) - 5)
  fit <- epidist::epidist(as_epidist_cure_model(d),
    prior = lognormal_prior(2.4, 0.2, -0.69, 0.3),
    backend = "cmdstanr", chains = 1, iter = 400, warmup = 200,
    refresh = 0, seed = 1
  )

  # the cut-off is recorded, one per case, so the check can replay the
  # real-time truncation
  info <- .cfr_info(fit)
  expect_false(anyNA(info$cases$obs_time))
  expect_length(info$cases$obs_time, sum(fit$data$n))
  expect_s3_class(pp_check_cfr(fit, "counts", ndraws = 50), "ggplot")
  expect_s3_class(pp_check_cfr(fit, "delay", ndraws = 50), "ggplot")
  # epidist_fit is the first class, so brms's generic reaches the cfrnow check
  expect_s3_class(brms::pp_check(fit, type = "delay", ndraws = 50), "ggplot")

  # the observed death count should sit inside the posterior-predictive spread
  reps <- .cfr_replicate(fit, 200)
  pd <- reps$counts$n[reps$counts$outcome == "deaths"]
  obs <- reps$observed_counts$n[reps$observed_counts$outcome == "deaths"]
  expect_gte(obs, stats::quantile(pd, 0.01))
  expect_lte(obs, stats::quantile(pd, 0.99))
})

test_that("the fit and pp_check_cfr replay a per-site cut-off", {
  skip_if_no_cmdstan()
  testthat::skip_if_not_installed("ggplot2")

  set.seed(40)
  ll <- rbind(
    cbind(simulate_linelist(n = 150, cfr = 0.4, mean = 12.49, sd = 6.66),
      site = "A"
    ),
    cbind(simulate_linelist(n = 150, cfr = 0.4, mean = 12.49, sd = 6.66),
      site = "B"
    )
  )
  # site A reported up to ten days before site B
  ll$site_cutoff <- as.Date(NA)
  ll$site_cutoff[ll$site == "A"] <- max(ll$onset_date) - 15
  ll$site_cutoff[ll$site == "B"] <- max(ll$onset_date) - 5

  d <- as_epidist_cure_model(ll, obs_time = "site_cutoff")
  fit <- epidist::epidist(as_epidist_cure_model(d),
    prior = lognormal_prior(2.4, 0.2, -0.69, 0.3),
    backend = "cmdstanr", chains = 1, iter = 400, warmup = 200,
    refresh = 0, seed = 1
  )

  # each fitted case kept its own site's cut-off, not the later of the two
  expect_length(unique(.cfr_info(fit)$cases$obs_time), 2L)
  expect_s3_class(pp_check_cfr(fit, "counts", ndraws = 50), "ggplot")
})

test_that("pp_check_cfr works when a formula covariate has missing values", {
  skip_if_no_cmdstan()
  testthat::skip_if_not_installed("ggplot2")

  set.seed(30)
  ll <- simulate_linelist(n = 200, cfr = 0.4, mean = 12.49, sd = 6.66)
  ll$age_group <- sample(c("young", "old"), nrow(ll), replace = TRUE)
  ll$age_group[c(5, 40)] <- NA
  d <- as_epidist_cure_model(ll,
    obs_time = max(ll$onset_date) - 5
  )

  # brms drops the NA-covariate rows during fitting; pp_check_cfr() must still
  # be able to replay the real-time truncation on the rows it kept
  fit <- suppressWarnings(epidist::epidist(as_epidist_cure_model(d),
    prior = lognormal_prior(2.4, 0.2, -0.69, 0.3),
    formula = brms::bf(mu ~ 1, prob ~ age_group),
    backend = "cmdstanr", chains = 1, iter = 400, warmup = 200,
    refresh = 0, seed = 1
  ))

  expect_s3_class(pp_check_cfr(fit, "counts", ndraws = 50), "ggplot")
})

test_that("replicates work when the delay runs far past a tight bound", {
  # A truncated delay only constrains the pmf on 0:(max - 1), so the posterior
  # runs to large locations: draws whose latent bulk sits well past the bound
  # are ordinary, and the replicate has to handle them.
  set.seed(7)
  nd <- 30
  n <- 200
  far <- .cfr_ppc_stats(
    matrix(1, nd, n), matrix(4.09, nd, n), matrix(0.5, nd, n), rep(Inf, n),
    "lognormal", FALSE, NULL, NULL, NULL,
    list(deaths = 1L, recoveries = NA_integer_, death_delays = 1),
    mx = 6
  )
  expect_identical(nrow(far$delays), as.integer(nd * n))
  expect_lte(max(far$delays$delay), 5)

  # and they follow the distribution the likelihood gives them
  empirical <- as.numeric(table(factor(far$delays$delay, levels = 0:5)))
  empirical <- empirical / sum(empirical)
  model <- primarycensored::dprimarycensored(
    0:5, stats::plnorm,
    pwindow = 1, swindow = 1, D = 6, meanlog = 4.09, sdlog = 0.5
  )
  expect_lt(sum(abs(empirical - model)) / 2, 0.02)
})

test_that("replicates follow each case only as long as the data did", {
  skip_if_no_cmdstan()

  set.seed(42)
  ll <- simulate_linelist(
    n = 400,
    cfr = 0.4,
    mean = c(death = 8.37, recovery = 14.59),
    sd = c(death = 4.46, recovery = 6.08)
  )
  # 40% of cases stop being followed two days after onset, so their outcome
  # never arrives
  early <- sample(nrow(ll), 160)
  ll$seen <- as.Date(NA)
  ll$seen[early] <- ll$onset_date[early] + 2
  ll$death_date[early] <- NA
  ll$recovery_date[early] <- NA
  d <- as_epidist_cure_model(ll,
    obs_time = max(ll$onset_date) - 5, last_contact_date = "seen"
  )
  fit <- epidist::epidist(as_epidist_cure_model(d),
    prior = lognormal_prior(2.0, 0.2, -0.69, 0.3) +
      lognormal_prior(2.6, 0.2, -0.92, 0.375, prefix = "r"),
    backend = "cmdstanr", chains = 1, iter = 500, warmup = 250,
    refresh = 0, seed = 42
  )

  # following every case to the cut-off instead would replicate far more
  # deaths and recoveries than were recorded, calling a working fit a misfit
  reps <- .cfr_replicate(fit, 200)
  for (what in c("deaths", "recoveries")) {
    pd <- reps$counts$n[reps$counts$outcome == what]
    obs <- reps$observed_counts$n[reps$observed_counts$outcome == what]
    expect_gte(obs, stats::quantile(pd, 0.025))
    expect_lte(obs, stats::quantile(pd, 0.975))
  }
})
