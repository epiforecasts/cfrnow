test_that("a retrospective fit matches the naive proportion", {
  skip_if_no_cmdstan()
  set.seed(11)
  ll <- simulate_linelist(n = 1500, cfr = 0.4, mean = 12.49, sd = 6.66)
  d <- as_epidist_cure_model(ll, obs_time = NULL) # every case resolved
  s <- cfrnow_summary(fit_quick(d, prior = otd))
  # with every case resolved the cure model reduces to deaths / cases
  expect_equal(
    s$q50[s$quantity == "prob"], attr(s, "naive_cfr"),
    tolerance = 0.03
  )
})

test_that("real-time correction lifts above naive and covers truth", {
  skip_if_no_cmdstan()
  set.seed(12)
  ll <- simulate_linelist(
    n = 2000,
    cfr = 0.6,
    onset_days = 40,
    mean = 12.49,
    sd = 6.66
  )
  d <- as_epidist_cure_model(ll, obs_time = max(ll$onset_date) - 2)
  fit <- fit_quick(d, prior = otd)
  s <- cfrnow_summary(fit)
  cfr <- s[s$quantity == "prob", ]
  # the corrected CFR is above the naive one
  expect_gt(cfr[["q50"]], attr(s, "naive_cfr"))
  expect_lt(cfr[["q2.5"]], 0.6) # 95% CrI covers the truth
  expect_gt(cfr[["q97.5"]], 0.6)
  expect_lt(epidist::epidist_diagnostics(fit)$max_rhat, 1.05)
})

test_that("the default priors fit without a user prior", {
  skip_if_no_cmdstan()
  set.seed(13)
  ll <- simulate_linelist(n = 500, cfr = 0.4, mean = 12.49, sd = 6.66)
  d <- as_epidist_cure_model(ll, obs_time = max(ll$onset_date) - 5)
  fit <- fit_quick(d)
  s <- cfrnow_summary(fit)
  expect_lt(s[s$quantity == "prob", "q2.5"], 0.4)
  expect_gt(s[s$quantity == "prob", "q97.5"], 0.4)
  expect_equal(attr(s, "cfr_prior_sd"), 1 / sqrt(12), tolerance = 0.03)
})

test_that("a gamma delay recovers the CFR and delay moments", {
  skip_if_no_cmdstan()
  set.seed(2)
  ll <- simulate_linelist(
    n = 2000,
    cfr = 0.4,
    onset_days = 40,
    mean = 8,
    sd = 4,
    family = stats::Gamma(link = "log")
  )
  d <- as_epidist_cure_model(ll, obs_time = max(ll$onset_date) - 2)
  s <- cfrnow_summary(fit_quick(d,
    family = stats::Gamma(link = "log"),
    prior = mean_shape_prior(2.08, 0.46, 1.39, 0.25)
  ))
  expect_lt(s[s$quantity == "prob", "q2.5"], 0.4)
  expect_gt(s[s$quantity == "prob", "q97.5"], 0.4)
  expect_equal(s[s$quantity == "delay_mean", "q50"], 8, tolerance = 0.8)
})

test_that("a weibull delay recovers the CFR and delay moments", {
  skip_if_no_cmdstan()
  set.seed(3)
  ll <- simulate_linelist(
    n = 2000,
    cfr = 0.4,
    onset_days = 40,
    mean = 11.74,
    sd = 7.97,
    family = brms::weibull()
  )
  d <- as_epidist_cure_model(ll, obs_time = max(ll$onset_date) - 2)
  s <- cfrnow_summary(fit_quick(d,
    family = brms::weibull(),
    prior = mean_shape_prior(2.46, 0.35, 0.4, 0.27)
  ))
  # Weibull mean = scale * Gamma(1 + 1/shape)
  true_mean <- 13 * gamma(1 + 1 / 1.5)
  expect_lt(s[s$quantity == "prob", "q2.5"], 0.4)
  expect_gt(s[s$quantity == "prob", "q97.5"], 0.4)
  expect_equal(
    s[s$quantity == "delay_mean", "q50"], true_mean,
    tolerance = 1.5
  )
})

test_that("a Weibull recovery delay compiles and gives sensible moments", {
  skip_if_no_cmdstan()
  set.seed(5)
  ll <- simulate_linelist(
    n = 2000,
    cfr = 0.4,
    onset_days = 40,
    mean = c(death = 12.75, recovery = 21),
    sd = c(death = 7, recovery = 9),
    family = stats::Gamma(link = "log"),
    recovery_family = brms::weibull()
  )
  d <- as_epidist_cure_model(ll, obs_time = max(ll$onset_date) - 2)
  fit <- fit_quick(
    as_epidist_cure_model(d, recovery_family = brms::weibull()),
    family = stats::Gamma(link = "log"),
    prior = mean_shape_prior(2.54, 0.43, 1.19, 0.3) +
      mean_shape_prior(3.04, 0.2, 0.88, 0.25, prefix = "r")
  )
  # differs from the gamma death delay
  expect_identical(fit$family$cfrnow$recovery_family, "weibull")
  s <- cfrnow_summary(fit)
  # onset-to-recovery ~21 (heavy censoring)
  rm <- s[s$quantity == "recovery_mean", ]
  expect_gt(rm[["q50"]], 17)
  expect_lt(rm[["q50"]], 26)
})

test_that("a fixed delay runs the Ghani and Nishiura estimator", {
  skip_if_no_cmdstan()
  set.seed(4)
  ll <- simulate_linelist(n = 1500, cfr = 0.5, mean = 12.49, sd = 6.66)
  d <- as_epidist_cure_model(ll, obs_time = NULL)
  s <- cfrnow_summary(fit_quick(d,
    prior = intercept_prior("constant(2.41)") +
      intercept_prior("constant(-0.67)", "sigma")
  ))
  # the delay is held constant
  delay <- s[s$quantity == "delay_mean", ]
  expect_identical(delay$q2.5, delay$q97.5)
  expect_lt(s[s$quantity == "prob", "q2.5"], 0.5)
  expect_gt(s[s$quantity == "prob", "q97.5"], 0.5)
})

test_that("the formula interface puts covariates on the CFR", {
  skip_if_no_cmdstan()
  set.seed(20)
  a <- simulate_linelist(n = 1200, cfr = 0.2, mean = 12.49, sd = 6.66)
  b <- simulate_linelist(n = 1200, cfr = 0.6, mean = 12.49, sd = 6.66)
  da <- as_epidist_cure_model(a, obs_time = NULL)
  db <- as_epidist_cure_model(b, obs_time = NULL)
  da$grp <- "low"
  db$grp <- "high"
  fit <- fit_quick(rbind(da, db),
    prior = otd, formula = brms::bf(mu ~ 1, prob ~ grp)
  )
  fe <- brms::fixef(fit)
  expect_true("prob_grplow" %in% rownames(fe))
  expect_lt(fe["prob_grplow", "Estimate"], 0) # low group < high group
})

test_that("a two-outcome fit times recoveries with their own family", {
  skip_if_no_cmdstan()
  set.seed(5)
  ll <- simulate_linelist(
    n = 2000,
    cfr = 0.4,
    onset_days = 40,
    mean = c(death = 12.75, recovery = 21),
    sd = c(death = 7, recovery = 9),
    family = stats::Gamma(link = "log"),
    recovery_family = brms::lognormal()
  )
  d <- as_epidist_cure_model(ll, obs_time = max(ll$onset_date) - 2)
  fit <- fit_quick(
    as_epidist_cure_model(d, recovery_family = brms::lognormal()),
    family = stats::Gamma(link = "log"),
    prior = mean_shape_prior(2.54, 0.43, 1.19, 0.3) +
      lognormal_prior(2.9, 0.3, -0.69, 0.4, prefix = "r")
  )
  expect_identical(fit$family$cfrnow$recovery_family, "lognormal")
  s <- cfrnow_summary(fit)
  rm <- s[s$quantity == "recovery_mean", ] # true 21
  expect_lt(rm[["q2.5"]], 21)
  expect_gt(rm[["q97.5"]], 21)
})

test_that("a young outbreak is flagged low-information", {
  skip_if_no_cmdstan()
  set.seed(10)
  ll <- simulate_linelist(
    n = 25,
    cfr = 0.5,
    onset_days = 10,
    mean = 12.49,
    sd = 6.66
  )
  d <- as_epidist_cure_model(ll, obs_time = min(ll$onset_date) + 3)
  fit <- fit_quick(d,
    prior = intercept_prior("constant(2.41)") +
      intercept_prior("constant(-0.67)", "sigma")
  )
  expect_true(attr(cfrnow_summary(fit), "cfr_low_information"))
})

test_that("cfrnow_summary() reports each stratum, strata columns first", {
  skip_if_no_cmdstan()
  set.seed(22)
  a <- simulate_linelist(n = 800, cfr = 0.25, mean = 12.49, sd = 6.66)
  b <- simulate_linelist(n = 800, cfr = 0.6, mean = 8.37, sd = 4.46)
  a$site <- "A"
  b$site <- "B"
  cure <- as_epidist_cure_model(rbind(a, b))
  s <- cfrnow_summary(fit_quick(cure,
    prior = otd, formula = brms::bf(mu ~ site, prob ~ 0 + site)
  ))
  expect_identical(names(s)[1:2], c("site", "quantity"))
  prob <- s[s$quantity == "prob", ]
  expect_identical(prob$site, c("A", "B"))
  expect_true(all(abs(prob$q50 - c(0.25, 0.60)) < 0.07))
  # the delay is summarised in each stratum, not at the intercept
  delay_mean <- s[s$quantity == "delay_mean", ]
  expect_identical(delay_mean$site, c("A", "B"))
  expect_equal(
    delay_mean$q50, exp(c(2.4, 2.0) + 0.5^2 / 2),
    tolerance = 0.1
  )
  # the weak-identification flag is not defined across strata
  expect_true(is.na(attr(s, "cfr_low_information")))
})

test_that("stored case data line up with the rows brms keeps", {
  set.seed(24)
  ll <- simulate_linelist(n = 30, cfr = 0.4, mean = 12.49, sd = 6.66)
  ll$age_group <- rep_len(c("young", "old"), nrow(ll))
  d <- as_epidist_cure_model(ll,
    obs_time = max(ll$onset_date)
  )
  d <- d[-1, ]

  for (custom_names in c(FALSE, TRUE)) {
    for (missing_covariate in c(FALSE, TRUE)) {
      input <- d
      if (custom_names) {
        rownames(input) <- paste0("case", seq_len(nrow(input)))
      }
      if (missing_covariate) input$age_group[c(3, 10)] <- NA
      expected <- input$onset[!is.na(input$age_group)]

      # Exercise brms preprocessing without compiling or sampling a model.
      fit <- suppressWarnings(epidist::epidist(as_epidist_cure_model(input),
        formula = brms::bf(mu ~ 1, prob ~ age_group), empty = TRUE
      ))
      info <- .cfr_info(fit)
      expect_identical(info$cases$onset, expected)
      expect_length(info$row, length(expected))
      expect_identical(sum(fit$data$n), length(expected))
    }
  }
})

test_that("loss recovers the loss probability and the delays", {
  skip_if_no_cmdstan()
  set.seed(11)
  ll <- simulate_linelist(
    n = 1500,
    cfr = 0.4,
    mean = c(death = 8.37, recovery = 14.59),
    sd = c(death = 4.46, recovery = 6.08)
  )
  # a case lost to follow-up never has its outcome recorded
  lost <- stats::runif(nrow(ll)) < 0.2
  ll$death_date[lost] <- NA
  ll$recovery_date[lost] <- NA
  d <- as_epidist_cure_model(ll, obs_time = max(ll$onset_date) - 5)

  fit <- fit_quick(as_epidist_cure_model(d, loss = "shared"),
    prior = lognormal_prior(2.0, 0.2, -0.69, 0.3) +
      lognormal_prior(2.6, 0.2, -0.92, 0.375, prefix = "r"),
    iter = 1000
  )
  s <- cfrnow_summary(fit)
  q <- function(x) s[s$quantity == x, c("q2.5", "q97.5")]

  expect_true("loss" %in% s$quantity)
  expect_gt(q("loss")$q2.5, 0.1)
  expect_lt(q("loss")$q97.5, 0.3)
  # the CFR and the delay mean are recovered, which they are not if the lost
  # cases are read as still unresolved
  expect_lt(q("prob")$q2.5, 0.4)
  expect_gt(q("prob")$q97.5, 0.4)
  expect_lt(q("delay_mean")$q2.5, exp(2.0 + 0.5^2 / 2))
  expect_gt(q("delay_mean")$q97.5, exp(2.0 + 0.5^2 / 2))
  expect_lt(epidist::epidist_diagnostics(fit)$max_rhat, 1.05)
})

test_that("cases unresolved far beyond the delays still sample", {
  skip_if_no_cmdstan()
  set.seed(21)
  ll <- simulate_linelist(
    n = 400,
    cfr = 0.4,
    mean = c(death = 5, recovery = 12),
    sd = c(death = 4, recovery = 4),
    family = stats::Gamma(link = "log")
  )
  # 30 cases whose outcome was never recorded, long after both delays run out
  never <- sample(nrow(ll), 30)
  ll$onset_date[never] <- min(ll$onset_date) - 90
  ll$death_date[never] <- NA
  ll$recovery_date[never] <- NA
  d <- as_epidist_cure_model(ll, obs_time = max(ll$onset_date))

  fit <- fit_quick(as_epidist_cure_model(d, loss = "shared"),
    family = stats::Gamma(link = "log"),
    prior = mean_shape_prior(1.67, 0.45, 0.47, 0.31) +
      mean_shape_prior(2.48, 0.5, 2.2, 0.33, prefix = "r"),
    iter = 1000
  )
  s <- cfrnow_summary(fit)
  # without the log-scale survival these cases stall the chain at its start
  expect_lt(epidist::epidist_diagnostics(fit)$max_rhat, 1.05)
  expect_gt(min(posterior::summarise_draws(fit, "ess_bulk")$ess_bulk,
    na.rm = TRUE
  ), 100)
  expect_gt(s[s$quantity == "loss", "q50"], 0.02)
})

test_that("an outcome-specific loss recovers a recovery-only loss", {
  skip_if_no_cmdstan()
  set.seed(31)
  ll <- simulate_linelist(
    n = 1500,
    cfr = 0.4,
    mean = c(death = 8.37, recovery = 14.59),
    sd = c(death = 4.46, recovery = 6.08)
  )
  # every death is recorded; a quarter of recoveries never are
  drop <- !is.na(ll$recovery_date) & stats::runif(nrow(ll)) < 0.25
  ll$recovery_date[drop] <- NA
  d <- as_epidist_cure_model(ll, obs_time = max(ll$onset_date) - 5)
  prior <- lognormal_prior(2.0, 0.2, -0.69, 0.3) +
    lognormal_prior(2.6, 0.2, -0.92, 0.375, prefix = "r")

  one_sided <- fit_quick(as_epidist_cure_model(d, loss = "recovery"),
    prior = prior, iter = 1000
  )
  s <- cfrnow_summary(one_sided)
  expect_true("loss_recovery" %in% s$quantity)
  expect_false("loss_death" %in% s$quantity)
  expect_lt(s[s$quantity == "prob", "q2.5"], 0.4)
  expect_gt(s[s$quantity == "prob", "q97.5"], 0.4)
  expect_gt(s[s$quantity == "loss_recovery", "q50"], 0.15)

  # assuming the same loss for both outcomes instead reads the missing
  # recoveries as deaths that have not happened yet
  shared <- fit_quick(as_epidist_cure_model(d, loss = "shared"),
    prior = prior, iter = 1000
  )
  expect_gt(cfrnow_summary(shared)[1, "q2.5"], 0.4)
})

test_that("a cure fit compiles with primarycensored's C++ header", {
  skip_if_no_cmdstan()
  skip_if_not(
    exists("pcd_stan_compile_args", asNamespace("primarycensored")),
    "primarycensored has no pcd_stan_compile_args()"
  )
  set.seed(13)
  ll <- simulate_linelist(n = 200, cfr = 0.4, mean = 12.49, sd = 6.66)
  cure <- as_epidist_cure_model(ll, obs_time = max(ll$onset_date) - 5)
  # the cure lpmf calls functions that have a C++ version, so epidist()
  # compiles it with the header on both backends
  code <- epidist::epidist(cure, fn = brms::make_stancode)
  cmdstanr_args <- primarycensored::pcd_stan_compile_args(code, "cmdstanr")
  expect_named(cmdstanr_args$stan_model_args, "user_header")
  rstan_args <- primarycensored::pcd_stan_compile_args(code, "rstan")
  expect_match(rstan_args$env[["PKG_CXXFLAGS"]], "-include", fixed = TRUE)
  backends <- c("cmdstanr", if (requireNamespace("rstan", quietly = TRUE)) {
    "rstan"
  })
  cfr <- vapply(backends, function(backend) {
    fit <- epidist::epidist(cure,
      prior = otd, backend = backend, chains = 1, iter = 800,
      refresh = 0, seed = 1
    )
    s <- cfrnow_summary(fit)
    return(s$q50[s$quantity == "prob"])
  }, numeric(1))
  expect_true(all(abs(cfr - 0.4) < 0.15))
  expect_lt(diff(range(cfr)), 0.05)
})

test_that("a fit with a growing primary event runs through post-processing", {
  skip_if_no_cmdstan()
  set.seed(24)
  ll <- simulate_linelist(n = 300, cfr = 0.4, mean = 12.49, sd = 6.66)
  cure <- as_epidist_cure_model(
    ll,
    obs_time = max(ll$onset_date) - 5, primary = "expgrowth"
  )
  fit <- fit_quick(cure,
    prior = otd + intercept_prior("normal(0, 0.25)", "pgrowth")
  )
  expect_true("pgrowth" %in% fit$family$dpars)
  s <- cfrnow_summary(fit)
  prob <- s[s$quantity == "prob", ]
  expect_lt(prob$q2.5, 0.4)
  expect_gt(prob$q97.5, 0.4)
  pi <- cfrnow_prob_death_draws(fit, ndraws = 10)
  expect_false(anyNA(pi$pi))
  inc <- cfrnow_incidence_draws(fit, times = 0:10, ndraws = 10)
  expect_false(anyNA(inc$value))
  expect_s3_class(pp_check_cfr(fit, ndraws = 10), "ggplot")
})
