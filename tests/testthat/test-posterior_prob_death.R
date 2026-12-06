test_that("posterior_prob_death rejects objects that are not cfrnow fits", {
  expect_error(posterior_prob_death(1), "cfrnow model")
  expect_error(
    posterior_prob_death(structure(list(), class = "brmsfit")),
    "cfrnow model"
  )
})

test_that(".delay_survivor matches primarycensored for each supported family", {
  nd <- 4
  y <- c(3, 8)
  pwindow <- c(1, 2)

  loc <- matrix(c(2.2, 2.4, 2.3, 2.5, 2.1, 2.6, 2.0, 2.7), nd, 2)
  sc <- matrix(0.5, nd, 2)
  s <- .delay_survivor("lognormal", y, pwindow, loc, sc)
  for (j in 1:2) {
    expected <- 1 - primarycensored::pprimarycensored(
      rep(y[j], nd), stats::plnorm,
      pwindow = pwindow[j], L = -Inf, D = Inf,
      meanlog = loc[, j], sdlog = sc[, j], check = FALSE
    )
    expect_equal(s[, j], expected)
  }

  loc_g <- matrix(c(8, 9, 10, 11, 7, 12, 6, 13), nd, 2)
  shape_g <- matrix(3, nd, 2)
  s_g <- .delay_survivor("gamma", y, pwindow, loc_g, shape_g)
  for (j in 1:2) {
    expected <- 1 - primarycensored::pprimarycensored(
      rep(y[j], nd), stats::pgamma,
      pwindow = pwindow[j], L = -Inf, D = Inf,
      shape = shape_g[, j], rate = shape_g[, j] / loc_g[, j], check = FALSE
    )
    expect_equal(s_g[, j], expected)
  }

  loc_w <- matrix(c(8, 9, 10, 11, 7, 12, 6, 13), nd, 2)
  shape_w <- matrix(1.5, nd, 2)
  s_w <- .delay_survivor("weibull", y, pwindow, loc_w, shape_w)
  for (j in 1:2) {
    scale_w <- loc_w[, j] / gamma(1 + 1 / shape_w[, j])
    expected <- 1 - primarycensored::pprimarycensored(
      rep(y[j], nd), stats::pweibull,
      pwindow = pwindow[j], L = -Inf, D = Inf,
      shape = shape_w[, j], scale = scale_w, check = FALSE
    )
    expect_equal(s_w[, j], expected)
  }
})

test_that(".delay_survivor truncates a bounded delay at its max", {
  nd <- 2
  y <- c(10, 14, 15)
  loc <- matrix(2.4, nd, 3)
  sc <- matrix(0.5, nd, 3)
  s <- .delay_survivor("lognormal", y, rep(1, 3), loc, sc, delay_max = 15)
  for (j in 1:2) {
    expected <- 1 - primarycensored::pprimarycensored(
      y[j], stats::plnorm,
      pwindow = 1, L = -Inf, D = 15, meanlog = 2.4, sdlog = 0.5
    )
    expect_equal(s[, j], rep(expected, nd))
  }
  # below the untruncated survivor, and 0 once follow-up reaches the bound
  expect_true(all(s[, 1:2] < .delay_survivor("lognormal", y[1:2], c(1, 1),
    loc[, 1:2], sc[, 1:2])))
  expect_equal(s[, 3], rep(0, nd))
})

test_that(".delay_survivor decreases in y (a longer follow-up survives less)", {
  loc <- matrix(2.4, 5, 1)
  sc <- matrix(0.5, 5, 1)
  s_short <- .delay_survivor("lognormal", 2, 1, loc, sc)
  s_long <- .delay_survivor("lognormal", 20, 1, loc, sc)
  expect_true(all(s_long < s_short))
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
  expect_equal(pi[, 4], rep(expected_censored, nd))
})

test_that(".pi_death reduces to S_R = 1 when there is no recovery delay", {
  prob <- matrix(0.4, 2, 1)
  s_d <- matrix(0.9, 2, 1)
  pi <- .pi_death(prob, s_d, 1, .CURE_CENSORED)
  expect_equal(pi[, 1], rep(0.4 * 0.9 / (0.4 * 0.9 + 0.6), 2))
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
  expect_equal(pi[, 1], rep(0.4 * u_d / (0.4 * u_d + 0.6 * u_r), 2))

  # far past both delays, only loss explains the case: pi falls back to the
  # prior odds weighted by each outcome's loss, where it was 0/0 without loss
  far <- .pi_death(
    prob, matrix(0, 2, 1), matrix(0, 2, 1), .CURE_CENSORED,
    loss_d = loss_d, loss_r = loss_r
  )
  expect_equal(far[, 1], rep(0.4 * 0.1 / (0.4 * 0.1 + 0.6 * 0.3), 2))
})

test_that("posterior_prob_death gives 0/1 draws matching outcome on a fully resolved fit", {
  skip_if_no_cmdstan()

  set.seed(1)
  ll <- simulate_linelist(n = 300, cfr = 0.4, delay = LogNormal(2.4, 0.5))
  d <- as_epidist_cure_model(ll, obs_time = NULL) # every case resolved: no censoring
  fit <- epidist::epidist(as_epidist_cure_model(d),
    prior = lognormal_prior(2.4, 0.2, -0.69, 0.3),
    backend = "cmdstanr", chains = 1, iter = 400, warmup = 200,
    refresh = 0, seed = 1
  )

  pi <- posterior_prob_death(fit)
  cases <- .cfr_info(fit)$cases
  # one row per case and draw, with the case's columns first
  expect_s3_class(pi, "tbl_df")
  expect_identical(names(pi), c(
    names(cases), ".row", ".chain", ".iteration", ".draw", "pi"
  ))
  expect_equal(nrow(pi), nrow(cases) * brms::ndraws(fit))
  # every draw reproduces the observed outcome exactly (no censored cases)
  expect_identical(pi$pi, as.numeric(pi$outcome == .CURE_DEATH))
  # averaging over cases reproduces the naive CFR for every draw
  by_draw <- tapply(pi$pi, pi$.draw, mean)
  expect_equal(
    as.vector(by_draw),
    rep(mean(cases$outcome == .CURE_DEATH), brms::ndraws(fit))
  )
})

test_that("posterior_prob_death gives an unresolved case's pi near prob or 0/1", {
  skip_if_no_cmdstan()

  set.seed(2)
  ll <- simulate_linelist(
    n = 600, cfr = 0.4, onset_days = 40, delay = LogNormal(2.4, 0.5)
  )
  d <- as_epidist_cure_model(ll, obs_time = max(ll$onset_date) - 2)
  fit <- epidist::epidist(as_epidist_cure_model(d),
    prior = lognormal_prior(2.4, 0.2, -0.69, 0.3),
    backend = "cmdstanr", chains = 1, iter = 400, warmup = 200,
    refresh = 0, seed = 1
  )

  pi <- posterior_prob_death(fit)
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

test_that(".delay_native_params gives matching p and q and the brms mean", {
  for (fam in c("gamma", "weibull")) {
    np <- .delay_native_params(fam, loc = 10, scale = 2.5)
    x <- c(1, 5, 10, 30)
    p <- do.call(np$pdist, c(list(x), np$args))
    expect_equal(do.call(np$qdist, c(list(p), np$args)), x)
    # brms parameterises gamma and weibull by their mean, mu
    mean_fn <- function(u) do.call(np$qdist, c(list(u), np$args))
    expect_equal(stats::integrate(mean_fn, 0, 1)$value, 10, tolerance = 1e-4)
  }
})
