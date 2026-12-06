# Name of a delay's second parameter: `sigma` for a lognormal delay and
# `shape` for gamma and Weibull. `prefix` is "r" for the recovery delay.
.scale_dpar <- function(family, prefix = "") {
  paste0(prefix, if (family == "lognormal") "sigma" else "shape")
}

# Native distribution and quantile functions for a delay family, with their
# arguments from the natural-scale `mu` and second parameter. Lognormal is
# already (meanlog, sdlog). Gamma and Weibull are mean-parameterised in brms,
# so become (shape, rate) and (shape, scale).
.delay_native_params <- function(family, loc, scale) {
  if (family == "lognormal") {
    list(
      pdist = stats::plnorm, qdist = stats::qlnorm,
      args = list(meanlog = loc, sdlog = scale)
    )
  } else if (family == "weibull") {
    list(
      pdist = stats::pweibull, qdist = stats::qweibull,
      args = list(shape = scale, scale = loc / gamma(1 + 1 / scale))
    )
  } else {
    list(
      pdist = stats::pgamma, qdist = stats::qgamma,
      args = list(shape = scale, rate = scale / loc)
    )
  }
}

# Distribution function of a delay, censored for the day of onset: the
# censored branch of cure_lpmf_death.stan / cure_lpmf_two_outcome.stan,
# evaluated with primarycensored's R censored CDF. `q`, `pwindow`, `loc` and
# `scale` are recycled to one value per row, and each row has its own
# parameters. `delay_max` truncates the delay where the likelihood does (Inf
# when unbounded).
.pcd_cdf <- function(family, q, pwindow, loc, scale, delay_max = Inf) {
  np <- .delay_native_params(family, loc, scale)
  do.call(primarycensored::pprimarycensored, c(
    list(
      q = q, pdist = np$pdist, pwindow = pwindow,
      L = -Inf, D = delay_max, check = FALSE
    ),
    np$args
  ))
}

# Distribution function of a delay at times `q` for a single case: `loc` and
# `scale` are length-ndraws vectors of natural-scale delay parameters (a
# column of posterior_linpred(transform = TRUE)), and `pwindow` is that case's
# onset window. Returns an ndraws x length(q) matrix.
.delay_cdf <- function(family, q, pwindow, loc, scale, delay_max = Inf) {
  nd <- length(loc)
  f <- .pcd_cdf(
    family, rep(q, each = nd), pwindow, rep(loc, length(q)),
    rep(scale, length(q)), delay_max
  )
  matrix(f, nd, length(q))
}

# Survivor function of a delay at each case's own follow-up time: `loc` and
# `scale` are ndraws x ncases matrices, and `y` and `pwindow` are
# length-ncases vectors, one value per case.
.delay_survivor <- function(family, y, pwindow, loc, scale, delay_max = Inf) {
  nd <- nrow(loc)
  s <- 1 - .pcd_cdf(
    family, rep(y, each = nd), rep(pwindow, each = nd), as.vector(loc),
    as.vector(scale), delay_max
  )
  matrix(s, nd, length(y))
}
