# Simulate replicate outcomes over posterior draws and replay the real-time
# observation process, then aggregate. Kept free of the fitted model so it can
# be tested directly: `cfr`, `loc` and `sc` (and their recovery counterparts)
# are ndraws-by-n matrices of per-draw, per-case parameters on the response
# scale, `h` is the per-case follow-up horizon, `mx` and `rmx` are the delays'
# upper bounds (Inf when unbounded), `loss_d` and `loss_r` are the per-draw,
# per-case probabilities that a fatal and a non-fatal case are lost to
# follow-up (NULL when the fit has no loss), and `observed` holds the observed
# death and recovery counts and the observed death delays.
.cfr_ppc_stats <- function(cfr, loc, sc, h, fam, use_rec, rloc, rsc, rfam,
                           observed, mx = Inf, rmx = Inf, loss_d = NULL,
                           loss_r = NULL, primary = NULL) {
  nd <- nrow(cfr)
  n <- ncol(cfr)
  # Each family's draws come from its brms mu-form: mu is the meanlog for a
  # lognormal and the mean for gamma and Weibull, and the second parameter is
  # the family's own shape (sdlog for a lognormal).
  # A recorded delay is the whole number of days from the recorded onset, so a
  # bound applies to the onset offset and the delay together; .draw_recorded()
  # draws them from the joint distribution the likelihood conditions on.
  draw_day <- function(loc_i, sc_i, family, delay_max, k) {
    if (!family %in% c("lognormal", "gamma", "weibull")) {
      cli::cli_abort(
        "pp_check_cfr() supports lognormal, gamma and weibull delays only."
      )
    }
    d <- .delay_native_params(family, loc_i, sc_i)
    return(.draw_recorded(
      length(loc_i), d, delay_max, .onset_sampler(primary, k)
    ))
  }

  counts <- vector("list", nd)
  delays <- vector("list", nd)
  for (k in seq_len(nd)) {
    fatal <- stats::runif(n) < cfr[k, ]
    # a case lost to follow-up has its outcome recorded nowhere
    kept <- function(loss) {
      if (is.null(loss)) {
        return(rep(TRUE, n))
      }
      return(stats::runif(n) >= loss[k, ])
    }
    kept_d <- kept(loss_d)
    delay_day <- draw_day(loc[k, ], sc[k, ], fam, mx, k)
    obs_death <- kept_d & fatal & (delay_day <= h - 1)

    cts <- data.frame(
      .draw = k, outcome = "deaths", n = sum(obs_death),
      stringsAsFactors = FALSE
    )
    if (use_rec) {
      rec_day <- draw_day(rloc[k, ], rsc[k, ], rfam, rmx, k)
      obs_rec <- kept(loss_r) & !fatal & (rec_day <= h - 1)
      cts <- rbind(cts, data.frame(
        .draw = k, outcome = "recoveries", n = sum(obs_rec),
        stringsAsFactors = FALSE
      ))
    }
    counts[[k]] <- cts
    dd <- delay_day[obs_death] # may be empty when a draw has no observed deaths
    delays[[k]] <- data.frame(.draw = rep(k, length(dd)), delay = dd)
  }

  observed_counts <- data.frame(
    outcome = "deaths", n = observed$deaths,
    stringsAsFactors = FALSE
  )
  if (use_rec) {
    observed_counts <- rbind(observed_counts, data.frame(
      outcome = "recoveries", n = observed$recoveries,
      stringsAsFactors = FALSE
    ))
  }

  return(list(
    counts = do.call(rbind, counts),
    observed_counts = observed_counts,
    delays = do.call(rbind, delays),
    observed_delays = data.frame(delay = observed$death_delays)
  ))
}

# The per-draw, per-case probability that a case of this outcome is lost to
# follow-up, or NULL when this half has no loss.
.ppc_loss <- function(info, which, lp) {
  part <- info$loss_parts[[which]]
  if (is.null(part) || .loss_is_off(part)) {
    return(NULL)
  }
  return(lp(part))
}

# Pull the per-draw, per-case CFR and delay parameters out of the fit with
# posterior_linpred (so covariate and time-varying fits work the same as
# intercept-only ones), then hand off to
# .cfr_ppc_stats.
.cfr_replicate <- function(object, ndraws) {
  info <- .cfr_info(object)
  if (is.null(info$cases$onset) || is.null(info$cases$follow_up)) {
    cli::cli_abort(paste0(
      "pp_check_cfr() needs each case's onset and follow-up; refit from a ",
      "line list passed to as_epidist_cure_model()."
    ))
  }
  d <- info$cases
  fam <- info$family
  scale_dpar <- .scale_dpar(fam)

  total <- brms::ndraws(object)
  ids <- if (ndraws >= total) {
    seq_len(total)
  } else {
    sort(sample.int(total, ndraws))
  }
  # one column per case, expanded from the pattern each was aggregated into
  lp <- function(dpar) {
    return(brms::posterior_linpred(
      object,
      dpar = dpar, transform = TRUE, draw_ids = ids
    )[, info$row, drop = FALSE])
  }
  cfr <- lp("prob")
  loc <- lp("mu")
  sc <- lp(scale_dpar)

  use_rec <- isTRUE(info$use_recovery)
  rloc <- rsc <- rfam <- NULL
  if (use_rec) {
    rfam <- info$recovery_family
    rscale_dpar <- .scale_dpar(rfam, prefix = "r")
    rloc <- lp("rmu")
    rsc <- lp(rscale_dpar)
  }

  # Per-case follow-up horizon, as as_epidist_cure_model() measured it: days
  # from the start of the onset window to the cut-off, or to the last contact
  # when that comes first. A retrospective fit watched every case indefinitely.
  h <- info$cases$follow_up

  observed <- list(
    deaths = sum(d$outcome == .CURE_DEATH),
    recoveries = if (use_rec) sum(d$outcome == .CURE_RECOVERY) else NA_integer_,
    death_delays = d$y[d$outcome == .CURE_DEATH]
  )
  return(.cfr_ppc_stats(
    cfr, loc, sc, h, fam, use_rec, rloc, rsc, rfam, observed,
    mx = info$delay_max %||% Inf,
    rmx = info$recovery_max %||% Inf,
    loss_d = .ppc_loss(info, "death", lp),
    loss_r = .ppc_loss(info, "recovery", lp),
    primary = .primary_draws(info$primary, lp)
  ))
}

.cfr_ppc_counts_plot <- function(reps) {
  return(ggplot2::ggplot(reps$counts, ggplot2::aes(x = .data[["n"]])) +
    ggplot2::geom_histogram(
      bins = 30, fill = epidist::epidist_palette()[1], alpha = 0.6
    ) +
    ggplot2::geom_vline(
      data = reps$observed_counts,
      ggplot2::aes(xintercept = .data[["n"]]), linewidth = 1
    ) +
    ggplot2::facet_wrap(~outcome, scales = "free") +
    ggplot2::labs(
      x = "count observed by the cut-off",
      y = "posterior-predictive draws",
      title = "Posterior-predictive check: observed counts",
      subtitle = "histogram = replicates, line = observed"
    ) +
    epidist::theme_epidist())
}

.cfr_ppc_delay_plot <- function(reps) {
  return(ggplot2::ggplot(mapping = ggplot2::aes(x = .data[["delay"]])) +
    ggplot2::stat_ecdf(
      data = reps$delays, ggplot2::aes(group = .data[[".draw"]]),
      geom = "step", colour = epidist::epidist_palette()[1], alpha = 0.2
    ) +
    ggplot2::stat_ecdf(
      data = reps$observed_delays, geom = "step", linewidth = 1
    ) +
    ggplot2::labs(
      x = "observed onset-to-death delay (days)", y = "ECDF",
      title = "Posterior-predictive check: observed delays",
      subtitle = "blue = replicates, black = observed"
    ) +
    epidist::theme_epidist())
}

#' Posterior-predictive check for a cfrnow fit
#'
#' Draws replicate line-list outcomes from the posterior and compares them with
#' the data the model was fit to, replaying the real-time observation process
#' (the onset-to-event timing and the cut-off censoring). Two checks are
#' available: the count of observed deaths by the cut-off (plus recoveries for a
#' two-outcome fit), and the distribution of the observed onset-to-death delays.
#'
#' The check reuses the fit's own posterior draws of the CFR and the delay, so
#' it works for covariate and time-varying `prob ~ ...` fits as well as
#' intercept-only ones. It needs the observation cut-off, which the model
#' records when the data come from a line list passed to
#' [as_epidist_cure_model()]; each case's follow-up
#' horizon is built from its own cut-off, so a per-case `obs_time` (e.g. one
#' cut-off per reporting site) is replayed correctly. A retrospective fit
#' (`obs_time = NULL`) has no truncation to replay, so every fatal case shows up
#' as a death.
#'
#' Only the quantities the model generates are checked: the observed death (and
#' recovery) counts and the observed onset-to-death delays. The split of the
#' remaining cases into censored versus untimed-resolved is not part of the
#' generative model, so it is left out.
#'
#' The check is stochastic: it subsamples posterior draws and simulates
#' outcomes, so call [set.seed()] beforehand for reproducible plots.
#'
#' @param object A cfrnow model fitted with [epidist::epidist()].
#' @param type Which check to plot: `"counts"` (default) or `"delay"`.
#' @param ndraws Number of posterior draws to replicate over. Defaults to 100,
#'   or fewer if the fit has fewer draws.
#' @return A `ggplot` object.
#' @examples
#' \dontrun{
#' ll <- simulate_linelist(
#'   n = 500, cfr = 0.4, mean = 12.49, sd = 6.64
#' )
#' d <- prepare_cfr_data(ll, obs_time = max(ll$onset_date) - 5)
#' fit <- epidist::epidist(as_epidist_cure_model(d), chains = 2, cores = 2)
#' pp_check_cfr(fit, type = "counts")
#' pp_check_cfr(fit, type = "delay")
#' }
#' @family fit
#' @export
pp_check_cfr <- function(object, type = c("counts", "delay"), ndraws = 100) {
  .cfr_info(object)
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    cli::cli_abort("pp_check_cfr() needs the ggplot2 package.")
  }
  type <- match.arg(type)
  reps <- .cfr_replicate(object, ndraws)
  if (type == "counts") {
    return(.cfr_ppc_counts_plot(reps))
  } else {
    return(.cfr_ppc_delay_plot(reps))
  }
}

#' @rdname pp_check_cfr
#' @param ... For a cfrnow fit, `type` and `ndraws`. For other `epidist`
#'   fits, passed on to [brms::pp_check()].
#' @details `brms::pp_check()` on a cfrnow fit calls `pp_check_cfr()`.
#' @exportS3Method brms::pp_check
pp_check.epidist_fit <- function(object, ...) {
  if (!inherits(object$family, "cfrnow_family")) {
    return(NextMethod())
  }
  return(pp_check_cfr(object, ...))
}

#' Draw recorded whole-day delays under a bound
#'
#' A recorded delay is `floor(onset_frac + delay)`, and a bound applies to that
#' sum, so offset and delay have to be drawn from their joint distribution
#' conditioned on staying inside it. Conditioning the delay alone would leave
#' the offset uniform, where the conditioning tilts it towards the early part
#' of the day by a factor proportional to `F(max - offset)`.
#'
#' The offset is therefore drawn from that tilted density, by rejection against
#' its largest value, `F(max)`; the delay then follows by inverting its CDF
#' over `[0, F(max - offset)]`. Acceptance depends only on how much of the
#' delay's mass sits in the last day before the bound, never on how far the
#' distribution runs past it, so a delay whose bulk is well beyond the bound
#' costs no more than one whose bulk is inside.
#'
#' @param n Number of delays to draw.
#' @param d A list of the family's distribution and quantile functions
#'   (`pdist`, `qdist`) and their named arguments (`args`), each a scalar or
#'   a vector of `n`.
#' @param delay_max The bound, or `Inf`.
#' @return An integer-valued vector of `n` recorded delays (whole days).
#' @noRd
.draw_recorded <- function(n, d, delay_max, onset = NULL) {
  pd <- function(x, args) do.call(d$pdist, c(list(x), args))
  qd <- function(u, args) do.call(d$qdist, c(list(u), args))
  # the onset's position within its day, uniform unless the primary event
  # distribution says otherwise
  onset <- onset %||% function(idx) stats::runif(length(idx))
  frac <- onset(seq_len(n))
  if (is.infinite(delay_max)) {
    return(floor(frac + qd(stats::runif(n), d$args)))
  }
  # each value is one value, or one per draw
  at <- function(v, i) if (length(v) == 1) v else v[i]
  args_at <- function(i) lapply(d$args, at, i = i)
  ceiling_mass <- pd(delay_max, d$args)
  if (any(ceiling_mass <= 0)) {
    cli::cli_abort(paste0(
      "the delay's `max` ({delay_max} days) leaves it no probability; raise ",
      "the max, or widen the delay."
    ))
  }
  # Only the offsets still to be accepted are redrawn; testing the settled ones
  # again would need every draw to accept at once, which never happens.
  pending <- seq_len(n)
  while (length(pending) > 0) {
    frac[pending] <- onset(pending)
    accept <- stats::runif(length(pending)) * at(ceiling_mass, pending) <=
      pd(delay_max - frac[pending], args_at(pending))
    pending <- pending[!accept]
  }
  u <- stats::runif(n) * pd(delay_max - frac, d$args)
  return(floor(frac + qd(u, d$args)))
}

# A sampler of the onset's position within its day for draw `k`, case by
# case, from the primary event distribution: NULL for a uniform primary.
.onset_sampler <- function(primary, k) {
  if (is.null(primary)) {
    return(NULL)
  }
  return(function(idx) {
    return(vapply(idx, function(j) {
      values <- lapply(primary$args, function(a) a[k, j])
      return(do.call(primary$rdist, c(list(1, 0, 1), values)))
    }, numeric(1)))
  })
}
