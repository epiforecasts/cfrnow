# Name of a delay's second parameter, such as `sigma` for a lognormal delay
# and `shape` for gamma and Weibull. `prefix` is "r" for the recovery delay.
.scale_dpar <- function(family, prefix = "") {
  return(paste0(prefix, epidist::epidist_family_dist(family)$dpars[2]))
}

# Native distribution and quantile functions for a delay family, with their
# arguments from the natural-scale `brms` parameters `loc` (`mu`) and `scale`
# (the second parameter), from epidist::epidist_family_dist().
.delay_native_params <- function(family, loc, scale) {
  delay_dist <- epidist::epidist_family_dist(family)
  return(list(
    pdist = delay_dist$p, qdist = delay_dist$q,
    args = delay_dist$args(
      stats::setNames(list(loc, scale), delay_dist$dpars)
    )
  ))
}

# Distribution function of a delay, censored for the day of onset: the
# censored branch of cure_lpmf_death.stan / cure_lpmf_two_outcome.stan,
# evaluated with primarycensored's R censored CDF. `q`, `pwindow`, `loc` and
# `scale` are recycled to one value per row, and each row has its own
# parameters. `delay_max` truncates the delay where the likelihood does (Inf
# when unbounded).
.pcd_cdf <- function(family, q, pwindow, loc, scale, delay_max = Inf,
                     primary = NULL) {
  np <- .delay_native_params(family, loc, scale)
  return(do.call(primarycensored::pprimarycensored, c(
    list(
      q = q, pdist = np$pdist, pwindow = pwindow,
      L = -Inf, D = delay_max, check = FALSE
    ),
    .primary_args(primary),
    np$args
  )))
}

# Distribution function of a delay at times `q` for a single case: `loc` and
# `scale` are length-ndraws vectors of natural-scale delay parameters (a
# column of posterior_linpred(transform = TRUE)), and `pwindow` is that case's
# onset window. Returns an ndraws x length(q) matrix.
.delay_cdf <- function(family, q, pwindow, loc, scale, delay_max = Inf,
                       primary = NULL) {
  nd <- length(loc)
  f <- .pcd_cdf(
    family, rep(q, each = nd), pwindow, rep(loc, length(q)),
    rep(scale, length(q)), delay_max,
    primary = .rep_primary(primary, times = length(q))
  )
  return(matrix(f, nd, length(q)))
}

# Survivor function of a delay at each case's own follow-up time: `loc` and
# `scale` are ndraws x ncases matrices, and `y` and `pwindow` are
# length-ncases vectors, one value per case.
.delay_survivor <- function(family, y, pwindow, loc, scale, delay_max = Inf,
                            primary = NULL) {
  nd <- nrow(loc)
  s <- 1 - .pcd_cdf(
    family, rep(y, each = nd), rep(pwindow, each = nd), as.vector(loc),
    as.vector(scale), delay_max,
    primary = .rep_primary(primary, as_vector = TRUE)
  )
  return(matrix(s, nd, length(y)))
}

# The primary event distribution of a fit, for primarycensored's R functions:
# NULL for a uniform primary, else a list with its density `ddist`, sampler
# `rdist` and `args`, the draws of its parameters from `get(dpar)`.
.primary_draws <- function(primary, get) {
  spec <- epidist::epidist_primary(primary %||% "uniform")
  if (length(spec$dpars) == 0) {
    return(NULL)
  }
  values <- lapply(spec$dpars, get)
  names(values) <- spec$args
  return(list(ddist = spec$ddist, rdist = spec$rdist, args = values))
}

# The arguments primarycensored's R functions take for a primary
# distribution: none for a uniform primary.
.primary_args <- function(primary) {
  if (is.null(primary)) {
    return(list())
  }
  return(list(dprimary = primary$ddist, dprimary_args = primary$args))
}

# A primary's parameter draws repeated as a delay's are: `times` over, or
# flattened from matrices.
.rep_primary <- function(primary, times = 1, as_vector = FALSE) {
  if (is.null(primary)) {
    return(NULL)
  }
  primary$args <- lapply(primary$args, function(x) {
    if (as_vector) {
      return(as.vector(x))
    } else {
      return(rep(x, times))
    }
  })
  return(primary)
}
