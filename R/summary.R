#' Naive deaths / cases ratio
#'
#' @param n_deaths,n_cases Death and case counts.
#' @return The naive ratio, or `NA` when there are no cases.
#' @noRd
naive_cfr <- function(n_deaths, n_cases) {
  if (n_cases == 0) {
    return(NA_real_)
  } else {
    return(n_deaths / n_cases)
  }
}

#' Correct the ascertained CFR for outcome-dependent ascertainment
#'
#' Shifts the logit-scale CFR draws by `-log(r)`; `r` = 1 leaves the CFR
#' unchanged. See [cfrnow_summary()] Details for the rationale.
#' @param logit_cfr Logit-scale CFR draws.
#' @param ascertainment_ratio Ratio `r` of the ascertainment probability of
#'   fatal to non-fatal cases.
#' @return CFR draws on the (0, 1) scale.
#' @noRd
.ascertainment_adjust <- function(logit_cfr, ascertainment_ratio) {
  return(stats::plogis(logit_cfr - log(ascertainment_ratio)))
}

# Draws of each quantity in each stratum: a named list of ndraws x nstrata
# matrices, using the posterior draws `ids` (NULL for all).
.cfr_quantities <- function(object, newdata, ascertainment_ratio = 1,
                            ids = NULL) {
  info <- .cfr_info(object)
  nd <- .with_addition_terms(newdata)
  linpred <- function(dpar, transform = TRUE) {
    return(brms::posterior_linpred(
      object,
      newdata = nd, dpar = dpar, transform = transform, draw_ids = ids
    ))
  }
  out <- list(
    prob = .ascertainment_adjust(
      linpred("prob", transform = FALSE), ascertainment_ratio
    )
  )
  delays <- as.data.frame(
    epidist::delay_summary_draws(object, newdata = nd, draw_ids = ids)
  )
  as_matrix <- function(x) matrix(x, ncol = nrow(newdata))
  delays <- delays[order(delays$.row, delays$.draw), ]
  out$delay_mean <- as_matrix(delays$mean)
  out$delay_sd <- as_matrix(delays$sd)
  if (isTRUE(info$use_recovery)) {
    rfam <- info$recovery_family
    rdpars <- epidist::epidist_family_dist(rfam)$dpars
    pars <- lapply(stats::setNames(rdpars, rdpars), function(dp) {
      return(as.vector(linpred(paste0("r", dp))))
    })
    recovery <- epidist::add_summaries(
      as.data.frame(pars),
      family = rfam
    )
    out$recovery_mean <- as_matrix(recovery$mean)
    out$recovery_sd <- as_matrix(recovery$sd)
  }
  for (dpar in info$loss_dpars) {
    nm <- c(loss = "loss", dloss = "loss_death", rloss = "loss_recovery")[dpar]
    out[[nm]] <- linpred(dpar)
  }
  return(out)
}

.check_ascertainment_ratio <- function(ascertainment_ratio) {
  ok <- checkmate::test_number(ascertainment_ratio, finite = TRUE) &&
    ascertainment_ratio > 0
  if (!ok) {
    cli::cli_abort(
      "{.arg ascertainment_ratio} must be a single positive number."
    )
  }
  return(invisible(ascertainment_ratio))
}

#' Posterior draws of the CFR and delays of a cure model
#'
#' Gives posterior draws of the corrected CFR (`prob`), the mean and standard
#' deviation of the onset-to-death delay (`delay_mean`, `delay_sd`), those of
#' the recovery delay for a two-outcome fit (`recovery_mean`, `recovery_sd`),
#' and the probability of being lost to follow-up for a fit with `loss`
#' (`loss`, or `loss_death` and `loss_recovery`), in each stratum.
#' [cfrnow_summary()] summarises them.
#'
#' @inheritParams cfrnow_summary
#' @inheritParams cfrnow_prob_death_draws
#' @return A `tibble` with one row per stratum, quantity and draw: the strata
#'   columns first, then `.row` (the stratum), `.chain`, `.iteration`,
#'   `.draw`, `quantity` and `value`.
#' @family postprocess
#' @export
#' @examples
#' \dontrun{
#' ll <- simulate_linelist(
#'   n = 500, cfr = 0.4, mean = 12.49, sd = 6.64
#' )
#' cure <- as_epidist_cure_model(ll, obs_time = max(ll$onset_date) - 5)
#' fit <- epidist::epidist(cure, chains = 2, cores = 2)
#' cfrnow_cfr_draws(fit, ndraws = 100)
#' }
cfrnow_cfr_draws <- function(object, newdata = NULL, ndraws = NULL,
                             ascertainment_ratio = 1) {
  .cfr_info(object)
  .check_ascertainment_ratio(ascertainment_ratio)
  ids <- .cfr_draw_ids(object, ndraws)
  strata <- as.data.frame(newdata %||% .covariate_patterns(object))
  qs <- .cfr_quantities(object, strata, ascertainment_ratio, ids)
  draws <- .cfr_draw_index(object, ids)
  nd <- nrow(draws)
  out <- lapply(names(qs), function(q) {
    stratum <- rep(seq_len(nrow(strata)), each = nd)
    return(tibble::tibble(
      strata[stratum, , drop = FALSE],
      .row = stratum,
      draws[rep(seq_len(nd), times = nrow(strata)), ],
      quantity = q,
      value = as.vector(qs[[q]])
    ))
  })
  return(do.call(rbind, out))
}

#' Summarise a mixture-cure CFR fit
#'
#' Reports the corrected CFR and the onset-to-death delay (mean and sd, in days)
#' as posterior means and quantiles, from [cfrnow_cfr_draws()].
#' Check convergence with [epidist::epidist_diagnostics()]. A
#' fit with `loss` also reports the estimated probability of being lost
#' to follow-up, as `loss`, or as `loss_death` and `loss_recovery` when the two
#' outcomes have their own. The
#' naive `deaths / cases` ratio is returned as an attribute; in real time it
#' underestimates the corrected CFR because not every fatal case has died by the
#' cut-off.
#'
#' When few deaths have resolved (a young outbreak) the CFR is only weakly
#' identified and its posterior stays close to the prior. This is reported via
#' the `cfr_low_information` attribute: `TRUE` when the CFR posterior sd exceeds
#' `info_tol` times the prior sd.
#'
#' Each quantity is reported for each stratum of `newdata`, which defaults to
#' [epidist::epidist_strata()]: one row per distinct combination of the
#' formula's variables, as in `epidist`'s post-processing.
#' The `cfr_low_information` flag is `NA` when there is more than one stratum.
#'
#' The CFR the model fits is the fatality risk among *ascertained* cases. When
#' ascertainment is outcome-dependent -- fatal and non-fatal cases entering the
#' line list at different rates -- this differs from the population CFR.
#' `ascertainment_ratio` (`r`) is the ratio of the ascertainment probability of
#' fatal to non-fatal cases; the reported CFR is shifted on the logit scale by
#' `-log(r)`, so `r` > 1 (fatal cases over-ascertained) lowers it and `r` < 1
#' (e.g. deaths not linked back to cases) raises it. It is supplied, not fitted,
#' and defaults to 1 (no correction); because the correction is a post-hoc logit
#' shift, sweep a range of `r` to show its leverage rather than trusting a
#' single value.
#'
#' The delay summaries come from [epidist::add_summaries()] at the delay's
#' population-level intercepts.
#' For delay draws by stratum, pass [epidist::epidist_strata()] to
#' [epidist::delay_parameter_draws()], then use [epidist::add_summaries()],
#' giving the delay family as `family` (for example `family = "lognormal"`).
#' The recovery delay's parameters are the `r`-prefixed columns of the same
#' draws.
#'
#' @param object A cfrnow model fitted with [epidist::epidist()].
#' @param newdata A data frame of strata, with the variables of the model's
#'   formulas.
#'   `NULL`, the default, uses [epidist::epidist_strata()].
#' @param probs Quantiles to report.
#' @param info_tol Low-information threshold: flag when the CFR posterior sd is
#'   more than this fraction of the prior sd. Defaults to 0.9.
#' @param ascertainment_ratio Ratio `r` of the ascertainment probability of
#'   fatal to non-fatal cases (see Details). A single positive number; defaults
#'   to 1 (no correction).
#' @return A data frame with one row per stratum and quantity: the strata
#'   columns first, then `quantity` and its summaries.
#'   The quantities are `prob`, `delay_mean` and `delay_sd`,
#'   `recovery_mean` and `recovery_sd` for a two-outcome fit, and `loss` (or
#'   `loss_death` and `loss_recovery`) for a fit with `loss`.
#'   It carries `naive_cfr`, `n_cases`, `n_deaths`, `cfr_prior_sd`,
#'   `cfr_low_information` and `ascertainment_ratio` attributes.
#'   `cfr_low_information` is `NA` when there is more than one stratum.
#' @family postprocess
#' @examples
#' \dontrun{
#' ll <- simulate_linelist(
#'   n = 500, cfr = 0.4, mean = 12.49, sd = 6.64
#' )
#' d <- prepare_cfr_data(ll, obs_time = max(ll$onset_date) - 5)
#' fit <- epidist::epidist(as_epidist_cure_model(d), chains = 2, cores = 2)
#' summarise_cfr(fit)
#' # fatal cases twice as likely to be ascertained as non-fatal ones
#' cfrnow_summary(fit, ascertainment_ratio = 2)
#' }
#' @export
cfrnow_summary <- function(object, newdata = NULL,
                           probs = c(0.025, 0.5, 0.975),
                           info_tol = 0.9, ascertainment_ratio = 1) {
  .cfr_info(object)
  .check_ascertainment_ratio(ascertainment_ratio)
  strata <- as.data.frame(newdata %||% .covariate_patterns(object))
  qs <- .cfr_quantities(object, strata, ascertainment_ratio)
  qcols <- paste0("q", probs * 100)
  out <- do.call(rbind, lapply(names(qs), function(q) {
    m <- qs[[q]]
    quantiles <- t(apply(m, 2, stats::quantile, probs = probs, names = FALSE))
    colnames(quantiles) <- qcols
    return(cbind(
      strata,
      quantity = q, mean = colMeans(m),
      as.data.frame(quantiles)
    ))
  }))
  rownames(out) <- NULL

  # Weak identification is a single-CFR diagnostic: undo the shift and measure
  # the CFR spread on the fitted (r = 1) scale against the r = 1 prior sd.
  # It is not defined across strata, where the CFR varies.
  prior_sd <- .prob_prior_sd(object$prior)
  low_info <- NA
  if (nrow(strata) == 1) {
    prob_obs <- stats::plogis(
      stats::qlogis(qs$prob[, 1]) +
        log(ascertainment_ratio)
    )
    low_info <- !is.na(prior_sd) && stats::sd(prob_obs) > info_tol * prior_sd
  }
  n_cases <- sum(object$data$n)
  n_deaths <- sum(object$data$n[object$data$outcome == .CURE_DEATH])
  attr(out, "naive_cfr") <- naive_cfr(n_deaths, n_cases)
  attr(out, "n_cases") <- n_cases
  attr(out, "n_deaths") <- n_deaths
  attr(out, "cfr_prior_sd") <- prior_sd
  attr(out, "cfr_low_information") <- low_info
  attr(out, "ascertainment_ratio") <- ascertainment_ratio
  return(out)
}

#' Prior sd of `prob` implied by a logit-scale Normal prior on its intercept
#'
#' Integrates the (0, 1)-scale sd from the `prob` intercept prior so
#' [cfrnow_summary()] can flag when the posterior is barely tighter than the
#' prior. Returns `NA` when the prior is not a `normal(mean, sd)` on the prob
#' intercept.
#' @param prior A `brmsprior`.
#' @return A numeric prior sd on the (0, 1) scale, or `NA`.
#' @noRd
.prob_prior_sd <- function(prior) {
  rows <- which(
    prior$dpar == "prob" & prior$class == "Intercept" & nzchar(prior$prior)
  )
  if (length(rows) != 1) {
    return(NA_real_)
  }
  m <- regmatches(
    prior$prior[rows],
    regexec("normal\\(([^,]+),\\s*([^)]+)\\)", prior$prior[rows])
  )[[1]]
  if (length(m) != 3) {
    return(NA_real_)
  }
  m_mean <- as.numeric(m[2])
  m_sd <- as.numeric(m[3])
  moment <- function(k) {
    return(stats::integrate(
      function(x) stats::plogis(x)^k * stats::dnorm(x, m_mean, m_sd),
      -Inf, Inf
    )$value)
  }
  return(sqrt(moment(2) - moment(1)^2))
}
