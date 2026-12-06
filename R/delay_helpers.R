# Name of a delay's second parameter, such as `sigma` for a lognormal delay
# and `shape` for gamma and Weibull. `prefix` is "r" for the recovery delay.
.scale_dpar <- function(family, prefix = "") {
  paste0(prefix, epidist::epidist_family_dist(family)$dpars[2])
}

# Native distribution and quantile functions for a delay family, with their
# arguments from the natural-scale `brms` parameters `loc` (`mu`) and `scale`
# (the second parameter), from epidist::epidist_family_dist().
.delay_native_params <- function(family, loc, scale) {
  delay_dist <- epidist::epidist_family_dist(family)
  list(
    pdist = delay_dist$p, qdist = delay_dist$q,
    args = delay_dist$args(
      stats::setNames(list(loc, scale), delay_dist$dpars)
    )
  )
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
