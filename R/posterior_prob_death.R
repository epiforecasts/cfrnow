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

# Bayes update of `prob` on a case's follow-up: p * U_D(y) / (p * U_D(y) +
# (1 - p) * U_R(y)) for a still-unresolved (censored) case, else the
# deterministic outcome (1 for a death, 0 for a recovery or resolved
# non-death). U is the probability of still being unresolved on that outcome's
# path: the survivor function S, or l + (1 - l) S when a case can be lost with
# probability l, as in the fit's likelihood. `prob`, `s_d`, `s_r`, `loss_d` and
# `loss_r` are ndraws x ncases matrices (`s_r` may be the scalar 1 when there is
# no recovery delay, and either loss NULL when that outcome is never lost);
# `outcome` has length ncases.
.pi_death <- function(prob, s_d, s_r, outcome, loss_d = NULL, loss_r = NULL) {
  unresolved <- function(s, loss) {
    if (is.null(loss)) s else loss + (1 - loss) * s
  }
  u_d <- unresolved(s_d, loss_d)
  u_r <- unresolved(s_r, loss_r)
  pi_death <- prob * u_d / (prob * u_d + (1 - prob) * u_r)
  pi_death[, outcome == .CURE_DEATH] <- 1
  pi_death[, outcome == .CURE_RECOVERY | outcome == .CURE_RESOLVED] <- 0
  pi_death
}

#' Posterior probability of death for each case
#'
#' [brms::posterior_linpred()] gives each case's `prob`, the probability of
#' death before anything about the case's outcome has been observed. For a
#' case still unresolved at the cut-off after `y` days of follow-up, this
#' updates `prob` with that follow-up by Bayes' rule (the censored branch of
#' the cure likelihood):
#' \deqn{\pi = \frac{p \, S_D(y)}{p \, S_D(y) + (1 - p) \, S_R(y)}}
#' where `S_D` and `S_R` are the survivor functions of the death and recovery
#' delays, censored for the day of onset and truncated at each delay's `max`,
#' and `S_R = 1` when the fit has no recorded recoveries. A fit with
#' `loss` replaces each survivor function `S` with `l + (1 - l) S`, where
#' `l` is the probability that a case with that outcome is lost to follow-up.
#' A case already resolved by the cut-off has a deterministic `pi`: 1 for an
#' observed death, 0 for a recovery or a resolved non-death.
#'
#' A case with little follow-up (small `y`) has `S_D(y)` close to 1, so its
#' `pi` sits close to its (covariate-specific) `prob`; only once it has been
#' followed for close to the typical delay does `pi` move away from `prob`
#' towards 0 or 1. Averaging `pi` over cases grouped by onset date therefore
#' gives the expected fatal fraction for each onset period without needing a
#' time trend in `prob`. For intervals on the fraction that actually dies, draw
#' each case's outcome from its `pi` before averaging. Estimates for the most
#' recent periods, whose cases have had little follow-up, lean towards the
#' fitted `prob` for those cases' covariates rather than their eventual
#' outcome.
#'
#' Works for any of the supported delay families and any `prob` or delay
#' `formula`, since the per-case parameters come from `posterior_linpred()`.
#'
#' @param object A cfrnow model fitted with [epidist::epidist()].
#' @return A `tibble` with one row per case the fit kept and posterior draw,
#'   following the conventions of [epidist::delay_parameter_draws()]. The
#'   case's columns from [as_epidist_cure_model()] come first, then `.row`
#'   (the case), `.chain`, `.iteration` and `.draw`, then `pi`, the
#'   probability of death. Rows run over draws within each case.
#' @examples
#' \dontrun{
#' ll <- simulate_linelist(
#'   n = 500, cfr = 0.4, delay = distspec::LogNormal(2.4, 0.5)
#' )
#' d <- prepare_cfr_data(ll, obs_time = max(ll$onset_date) - 5)
#' fit <- epidist::epidist(as_epidist_cure_model(d), chains = 1)
#' pi <- posterior_prob_death(fit)
#'
#' # real-time CFR by onset week: draw each case's outcome from its pi, then
#' # take the fatal fraction of the cases in each week
#' pi$fatal <- rbinom(nrow(pi), 1, pi$pi)
#' pi$week <- cut(pi$onset, "week")
#' by_week <- aggregate(fatal ~ .draw + week, pi, mean)
#' aggregate(fatal ~ week, by_week, quantile, probs = c(0.025, 0.5, 0.975))
#' }
#' @family fit
#' @export
posterior_prob_death <- function(object) {
  info <- .cfr_info(object)
  d <- info$cases
  fam <- info$family
  scale_dpar <- if (fam == "lognormal") "sigma" else "shape"
  # Work on the fitted patterns of cases, then expand to cases at the end.
  pat <- object$data
  lp <- function(dpar) {
    brms::posterior_linpred(object, dpar = dpar, transform = TRUE)
  }
  prob <- lp("prob")
  # Only a censored pattern needs its survivor functions; .pi_death() sets
  # the resolved ones to 0 or 1.
  cens <- pat$outcome == .CURE_CENSORED
  survivor <- function(family, mu, shape, delay_max) {
    s <- matrix(1, nrow(prob), nrow(pat))
    if (any(cens)) {
      s[, cens] <- .delay_survivor(family, pat$y[cens], pat$pwindow[cens],
        lp(mu)[, cens, drop = FALSE], lp(shape)[, cens, drop = FALSE],
        delay_max = delay_max
      )
    }
    s
  }
  s_d <- survivor(fam, "mu", scale_dpar, info$delay_max %||% Inf)

  s_r <- 1
  loss_r <- NULL
  if (isTRUE(info$use_recovery)) {
    rfam <- info$recovery_family
    rscale_dpar <- if (rfam == "lognormal") "rsigma" else "rshape"
    s_r <- survivor(rfam, "rmu", rscale_dpar, info$recovery_max %||% Inf)
    loss_r <- .ppc_loss(info, "recovery", lp)
  }

  pi_death <- .pi_death(prob, s_d, s_r, pat$outcome,
    loss_d = .ppc_loss(info, "death", lp),
    loss_r = loss_r
  )[, info$row, drop = FALSE]

  # posterior_linpred() returns draws in chain order, as epidist numbers them.
  nd <- nrow(pi_death)
  case <- rep(seq_len(nrow(d)), each = nd)
  out <- tibble::as_tibble(as.data.frame(d)[case, , drop = FALSE])
  out$.row <- case
  draws <- epidist::epidist_draw_index(object)
  out[names(draws)] <- draws[rep(seq_len(nd), times = nrow(d)), ]
  out$pi <- as.vector(pi_death)
  out
}
