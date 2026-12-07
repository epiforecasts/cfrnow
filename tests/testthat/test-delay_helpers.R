test_that(".scale_dpar names the delay's second parameter", {
  expect_identical(.scale_dpar("lognormal"), "sigma")
  expect_identical(.scale_dpar("gamma"), "shape")
  expect_identical(.scale_dpar("weibull", prefix = "r"), "rshape")
})

test_that(".delay_native_params gives matching p and q and the brms mean", {
  for (fam in c("gamma", "weibull")) {
    np <- .delay_native_params(fam, loc = 10, scale = 2.5)
    x <- c(1, 5, 10, 30)
    p <- do.call(np$pdist, c(list(x), np$args))
    expect_equal(
      do.call(np$qdist, c(list(p), np$args)), x,
      tolerance = testthat_tolerance()
    )
    # brms parameterises gamma and weibull by their mean, mu
    mean_fn <- function(u) do.call(np$qdist, c(list(u), np$args))
    expect_equal(stats::integrate(mean_fn, 0, 1)$value, 10, tolerance = 1e-4)
  }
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
    expect_identical(s[, j], expected)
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
    expect_identical(s_g[, j], expected)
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
    expect_identical(s_w[, j], expected)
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
    expect_identical(s[, j], rep(expected, nd))
  }
  # below the untruncated survivor, and 0 once follow-up reaches the bound
  expect_true(all(s[, 1:2] < .delay_survivor(
    "lognormal", y[1:2], c(1, 1),
    loc[, 1:2], sc[, 1:2]
  )))
  expect_identical(s[, 3], rep(0, nd))
})

test_that(".delay_survivor decreases in y (a longer follow-up survives less)", {
  loc <- matrix(2.4, 5, 1)
  sc <- matrix(0.5, 5, 1)
  s_short <- .delay_survivor("lognormal", 2, 1, loc, sc)
  s_long <- .delay_survivor("lognormal", 20, 1, loc, sc)
  expect_true(all(s_long < s_short))
})

test_that(".delay_cdf matches primarycensored at each time", {
  loc <- c(2.2, 2.6)
  sc <- c(0.5, 0.4)
  times <- c(0, 3, 10)
  f <- .delay_cdf("lognormal", times, 1, loc, sc)
  expect_identical(dim(f), c(2L, 3L))
  for (k in seq_along(times)) {
    expected <- primarycensored::pprimarycensored(
      rep(times[k], 2), stats::plnorm,
      pwindow = 1, L = -Inf, D = Inf, meanlog = loc, sdlog = sc,
      check = FALSE
    )
    expect_identical(f[, k], expected)
  }
})

test_that(".delay_cdf matches primarycensored for gamma and Weibull delays", {
  loc <- c(8, 12)
  shape <- c(2, 3)
  times <- c(0, 5, 15)
  expected <- function(pdist, ...) {
    cdf <- sapply(times, function(t) {
      return(primarycensored::pprimarycensored(
        rep(t, 2), pdist,
        pwindow = 1, L = -Inf, D = Inf, ..., check = FALSE
      ))
    })
    return(cdf)
  }
  expect_identical(
    .delay_cdf("gamma", times, 1, loc, shape),
    expected(stats::pgamma, shape = shape, rate = shape / loc)
  )
  expect_identical(
    .delay_cdf("weibull", times, 1, loc, shape),
    expected(
      stats::pweibull,
      shape = shape, scale = loc / gamma(1 + 1 / shape)
    )
  )
})

test_that(".delay_cdf reaches 1 at a bounded delay's max", {
  f <- .delay_cdf("lognormal", c(10, 15, 20), 1, 2.4, 0.5, delay_max = 15)
  expected <- primarycensored::pprimarycensored(
    10, stats::plnorm,
    pwindow = 1, L = -Inf, D = 15, meanlog = 2.4, sdlog = 0.5
  )
  expect_identical(f[1, 1], expected)
  expect_identical(f[1, 2:3], c(1, 1))
})

test_that(".pcd_cdf uses an exponential growth primary", {
  r <- c(0.2, -0.3)
  primary <- list(ddist = primarycensored::dexpgrowth, args = list(r = r))
  got <- .pcd_cdf("lognormal", c(5, 8), 1, c(2.2, 2.4), c(0.5, 0.4),
    primary = primary
  )
  expected <- vapply(1:2, function(i) {
    return(primarycensored::pprimarycensored(
      c(5, 8)[i], stats::plnorm,
      pwindow = 1,
      dprimary = primarycensored::dexpgrowth,
      dprimary_args = list(r = r[i]),
      meanlog = c(2.2, 2.4)[i], sdlog = c(0.5, 0.4)[i]
    ))
  }, numeric(1))
  expect_identical(got, expected)
})
