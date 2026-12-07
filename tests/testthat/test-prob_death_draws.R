test_that("cfrnow_prob_death_draws rejects objects that are not cfrnow fits", {
  expect_error(cfrnow_prob_death_draws(1), "cfrnow model")
  expect_error(
    cfrnow_prob_death_draws(structure(list(), class = "brmsfit")),
    "cfrnow model"
  )
})

test_that(".pi_death applies Bayes' rule to censored cases only", {
  nd <- 3
  n <- 4
  prob <- matrix(0.3, nd, n)
  s_d <- matrix(0.8, nd, n)
  s_r <- matrix(0.6, nd, n)
  outcome <- c(.CURE_DEATH, .CURE_RECOVERY, .CURE_RESOLVED, .CURE_CENSORED)

  pi <- .pi_death(prob, s_d, s_r, outcome)
  expect_true(all(pi[, 1] == 1)) # observed death
  expect_true(all(pi[, 2] == 0)) # observed recovery
  expect_true(all(pi[, 3] == 0)) # resolved non-death

  expected_censored <- 0.3 * 0.8 / (0.3 * 0.8 + 0.7 * 0.6)
  expect_identical(pi[, 4], rep(expected_censored, nd))
})

test_that(".pi_death reduces to S_R = 1 when there is no recovery delay", {
  prob <- matrix(0.4, 2, 1)
  s_d <- matrix(0.9, 2, 1)
  pi <- .pi_death(prob, s_d, 1, .CURE_CENSORED)
  expect_identical(pi[, 1], rep(0.4 * 0.9 / (0.4 * 0.9 + 0.6), 2))
})

test_that(".pi_death allows a censored case to have been lost", {
  prob <- matrix(0.4, 2, 1)
  loss_d <- matrix(0.1, 2, 1)
  loss_r <- matrix(0.3, 2, 1)
  pi <- .pi_death(
    prob, matrix(0.8, 2, 1), matrix(0.6, 2, 1), .CURE_CENSORED,
    loss_d = loss_d, loss_r = loss_r
  )
  u_d <- 0.1 + 0.9 * 0.8
  u_r <- 0.3 + 0.7 * 0.6
  expect_identical(pi[, 1], rep(0.4 * u_d / (0.4 * u_d + 0.6 * u_r), 2))

  # far past both delays, only loss explains the case: pi falls back to the
  # prior odds weighted by each outcome's loss, where it was 0/0 without loss
  far <- .pi_death(
    prob, matrix(0, 2, 1), matrix(0, 2, 1), .CURE_CENSORED,
    loss_d = loss_d, loss_r = loss_r
  )
  expect_identical(far[, 1], rep(0.4 * 0.1 / (0.4 * 0.1 + 0.6 * 0.3), 2))
})

test_that("cfrnow_prob_death_draws gives 0/1 draws matching outcome on a fully resolved fit", {
  skip_if_no_cmdstan()

  set.seed(1)
  ll <- simulate_linelist(n = 300, cfr = 0.4, mean = 12.49, sd = 6.66)
  d <- as_epidist_cure_model(ll, obs_time = NULL) # every case resolved: no censoring
  fit <- epidist::epidist(as_epidist_cure_model(d),
    prior = lognormal_prior(2.4, 0.2, -0.69, 0.3),
    backend = "cmdstanr", chains = 1, iter = 400, warmup = 200,
    refresh = 0, seed = 1
  )

  pi <- cfrnow_prob_death_draws(fit)
  cases <- .cfr_info(fit)$cases
  # one row per case and draw, with the case's columns first
  expect_s3_class(pi, "tbl_df")
  expect_identical(names(pi), c(
    names(cases), ".row", ".chain", ".iteration", ".draw", "pi"
  ))
  expect_identical(nrow(pi), nrow(cases) * brms::ndraws(fit))
  # every draw reproduces the observed outcome exactly (no censored cases)
  expect_identical(pi$pi, as.numeric(pi$outcome == .CURE_DEATH))
  # averaging over cases reproduces the naive CFR for every draw
  by_draw <- tapply(pi$pi, pi$.draw, mean)
  expect_equal(
    as.vector(by_draw),
    rep(mean(cases$outcome == .CURE_DEATH), brms::ndraws(fit)),
    tolerance = testthat_tolerance()
  )
})

test_that("cfrnow_prob_death_draws gives an unresolved case's pi near prob or 0/1", {
  skip_if_no_cmdstan()

  set.seed(2)
  ll <- simulate_linelist(
    n = 600,
    cfr = 0.4,
    onset_days = 40,
    mean = 12.49,
    sd = 6.66
  )
  d <- as_epidist_cure_model(ll, obs_time = max(ll$onset_date) - 2)
  fit <- epidist::epidist(as_epidist_cure_model(d),
    prior = lognormal_prior(2.4, 0.2, -0.69, 0.3),
    backend = "cmdstanr", chains = 1, iter = 400, warmup = 200,
    refresh = 0, seed = 1
  )

  pi <- cfrnow_prob_death_draws(fit)
  cases <- .cfr_info(fit)$cases
  # rows run over draws within each case
  pi_mat <- matrix(pi$pi, ncol = nrow(cases))
  expect_identical(pi$.row, rep(seq_len(nrow(cases)), each = nrow(pi_mat)))
  cens <- which(cases$outcome == .CURE_CENSORED)
  expect_gt(length(cens), 0)

  # a censored case's pi lies strictly inside (0, 1)
  expect_true(all(pi_mat[, cens] > 0 & pi_mat[, cens] < 1))

  # the least-followed-up censored case (smallest y) sits closest to prob;
  # its pi should not have moved as far towards 0 as the longest-followed one
  y_cens <- cases$y[cens]
  newest <- cens[which.min(y_cens)]
  oldest <- cens[which.max(y_cens)]
  prob_draws <- brms::posterior_linpred(
    fit,
    dpar = "prob", transform = TRUE
  )
  dist_newest <- abs(rowMeans(prob_draws) - rowMeans(pi_mat[, newest, drop = FALSE]))
  dist_oldest <- abs(rowMeans(prob_draws) - rowMeans(pi_mat[, oldest, drop = FALSE]))
  expect_lt(mean(dist_newest), mean(dist_oldest))
})

test_that("cfrnow_prob_death_draws() takes ndraws and newdata", {
  skip_if_no_cmdstan()

  set.seed(5)
  ll <- simulate_linelist(n = 200, cfr = 0.4, mean = 12.49, sd = 6.66)
  cutoff <- max(ll$onset_date) - 5
  cure <- as_epidist_cure_model(ll, obs_time = cutoff)
  fit <- epidist::epidist(cure,
    prior = lognormal_prior(2.4, 0.2, -0.69, 0.3),
    backend = "cmdstanr", chains = 1, iter = 300, warmup = 150,
    refresh = 0, seed = 1
  )

  pi <- cfrnow_prob_death_draws(fit, ndraws = 20)
  expect_identical(length(unique(pi$.draw)), 20L)
  expect_identical(nrow(pi), nrow(cure) * 20L)

  # newdata gives one row per draw for each of its cases
  new_cases <- cure[c(1, 2, 3), ]
  pn <- cfrnow_prob_death_draws(fit, newdata = new_cases, ndraws = 10)
  expect_identical(nrow(pn), 30L)
  expect_identical(sort(unique(pn$.row)), 1:3)
  dead <- pn$outcome == .CURE_DEATH
  expect_true(all(pn$pi[dead] == 1))
})
