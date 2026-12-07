#' Pointwise log-likelihood and posterior predictions of a cfrnow fit
#'
#' The `log_lik` and `posterior_predict` methods of the cfrnow custom family,
#' used by [brms::log_lik()], [brms::loo()] and [brms::posterior_predict()].
#'
#' Rows of the fitted data are unique patterns of cases, and `n` is the
#' number of cases sharing each pattern.
#' The log-likelihood of a row is that of one case times `n`, so the row
#' log-likelihoods sum to the log-likelihood the model is fitted to.
#' `loo` then leaves out one pattern at a time, which is the same as leaving
#' out one case only when every `n` is one.
#' The log-likelihood of one case is the R version of the Stan likelihood in
#' `inst/stan`, built on [primarycensored::dprimarycensored()] and
#' [primarycensored::pprimarycensored()].
#'
#' The response of the model mixes delays with follow-up times, so it has no
#' posterior predictions.
#' [pp_check_cfr()] gives posterior predictive checks instead.
#'
#' @param i Row of the fitted data.
#' @param prep A `brmsprep` object.
#' @param ... Not used.
#' @return A vector with one value per draw.
#' @name cfrnow-predict
#' @keywords internal
NULL

#' @rdname cfrnow-predict
.cfr_log_lik <- function(i, prep, ...) {
  meta <- prep$family$cfrnow
  dp <- function(name) {
    return(brms::get_dpar(prep, name, i = i))
  }
  y <- prep$data$Y[i]
  outcome <- prep$data$vreal1[i]
  pwindow <- prep$data$vreal2[i]
  swindow <- prep$data$vreal3[i]
  prob <- dp("prob")
  loss <- lapply(meta$loss_parts %||% .loss_parts("none"), function(part) {
    if (.loss_is_off(part)) {
      return(NULL)
    } else {
      return(dp(part))
    }
  })
  primary <- .primary_draws(meta$primary, dp)
  delay <- function(prefix, family, delay_max) {
    return(list(
      family = family, loc = dp(paste0(prefix, "mu")),
      scale = dp(.scale_dpar(family, prefix)), max = delay_max %||% Inf,
      primary = primary
    ))
  }
  death <- delay("", meta$family, meta$delay_max)
  recovery <- if (isTRUE(meta$use_recovery)) {
    delay("r", meta$recovery_family, meta$recovery_max)
  }
  out <- .cure_loglik(
    outcome, y, pwindow, swindow, prob, death, recovery, loss
  )
  weight <- prep$data$weights[i] %||% 1
  return(rep_len(weight * out, prep$ndraws))
}

#' @rdname cfrnow-predict
.cfr_posterior_predict <- function(i, prep, ...) {
  return(cli::cli_abort(paste0(
    "Posterior predictions of the response are not available for the cfrnow ",
    "cure model. Use `pp_check_cfr()` for posterior predictive checks."
  )))
}

#' The log-likelihood of one case of the cure model
#'
#' Mirrors `cure_lpmf_death.stan` when `recovery` is `NULL` and
#' `cure_lpmf_two_outcome.stan` otherwise.
#'
#' @param outcome,y,pwindow,swindow The case's outcome code, delay or
#'   follow-up time, and primary and secondary censoring windows.
#' @param prob Draws of the probability of death.
#' @param death,recovery Lists with the delay `family`, draws of its
#'   natural-scale `loc` and `scale` parameters, its `max`, and its `primary`
#'   event distribution (`NULL` for uniform).
#'   `recovery` is `NULL` for a death-only fit.
#' @param loss A list with draws of the `death` and `recovery` loss
#'   probabilities, each `NULL` when that outcome is never lost.
#' @return A vector of log-likelihoods, one per draw.
#' @noRd
.cure_loglik <- function(outcome, y, pwindow, swindow, prob, death,
                         recovery = NULL, loss = list()) {
  # primarycensored's R functions recycle the parameters to the length of
  # the delay, so it is given once per draw.
  y <- rep(y, max(lengths(c(
    list(prob), death[c("loc", "scale")], recovery[c("loc", "scale")], loss
  ))))
  kept <- function(l) if (is.null(l)) 0 else log1p(-l)
  timed <- function(d) {
    np <- .delay_native_params(d$family, d$loc, d$scale)
    pmf <- do.call(primarycensored::dprimarycensored, c(
      list(
        x = y, pdist = np$pdist, pwindow = pwindow, swindow = swindow,
        D = d$max, check = FALSE
      ),
      .primary_args(d$primary),
      np$args
    ))
    return(log(pmf))
  }
  log_cdf <- function(d) {
    cdf <- .pcd_cdf(d$family, y, pwindow, d$loc, d$scale, d$max,
      primary = d$primary
    )
    return(log(cdf))
  }
  # The log cdf is floored below 0 as in the Stan code, so that a cdf rounded
  # to 1 keeps the case very unlikely instead of impossible.
  log_surv <- function(d) {
    return(.log1m_exp(.floor_log(log_cdf(d))))
  }
  if (outcome == .CURE_DEATH) {
    return(kept(loss$death) + log(prob) + timed(death))
  }
  if (is.null(recovery)) {
    if (outcome == .CURE_RESOLVED) {
      return(log1p(-prob))
    }
    return(.log1m_exp(.floor_log(log(prob) + log_cdf(death))))
  }
  if (outcome == .CURE_RECOVERY) {
    return(kept(loss$recovery) + log1p(-prob) + timed(recovery))
  }
  if (outcome == .CURE_RESOLVED) {
    return(kept(loss$recovery) + log1p(-prob))
  }
  unresolved <- list(
    if (!is.null(loss$death)) log(prob) + log(loss$death),
    if (!is.null(loss$recovery)) log1p(-prob) + log(loss$recovery),
    log(prob) + kept(loss$death) + log_surv(death),
    log1p(-prob) + kept(loss$recovery) + log_surv(recovery)
  )
  return(.log_sum_exp_rows(do.call(cbind, unresolved)))
}

# Stan's `x > -1e-12 ? -1e-12 : x`, which lets a NaN through.
.floor_log <- function(x) {
  return(ifelse(!is.na(x) & x > -1e-12, -1e-12, x))
}

# log(1 - exp(x)) for x < 0, accurate near 0 and for large negative x.
.log1m_exp <- function(x) {
  return(ifelse(x > -log(2), log(-expm1(x)), log1p(-exp(x))))
}

# log(sum(exp(x))) of each row of a matrix.
.log_sum_exp_rows <- function(x) {
  mx <- apply(x, 1, max)
  mx[!is.finite(mx)] <- 0
  return(mx + log(rowSums(exp(x - mx))))
}
