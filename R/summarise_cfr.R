#' Naive deaths / cases ratio
#'
#' @param n_deaths,n_cases Death and case counts.
#' @return The naive ratio, or `NA` when there are no cases.
#' @noRd
naive_cfr <- function(n_deaths, n_cases) {
  if (n_cases == 0) NA_real_ else n_deaths / n_cases
}

#' Mean and sd (days) of a delay from its intercept draws
#'
#' Reads the delay's population-level intercepts, maps them to the response
#' scale and summarises them with [epidist::add_summaries()]. The location is
#' `mu` (meanlog for a lognormal, the log mean for gamma and Weibull) and the
#' second parameter (`sigma` or `shape`) is log-linked. `prefix = "r"` reads
#' the recovery delay's intercepts.
#' @noRd
.delay_summaries <- function(dr, family, prefix = "") {
  shape <- if (family == "lognormal") "sigma" else "shape"
  loc <- if (nzchar(prefix)) paste0("b_", prefix, "mu_Intercept") else
    "b_Intercept"
  pars <- data.frame(mu = dr[[loc]])
  if (family != "lognormal") {
    pars$mu <- exp(pars$mu)
  }
  pars[[shape]] <- exp(dr[[paste0("b_", prefix, shape, "_Intercept")]])
  out <- epidist::add_summaries(pars, family = family)
  list(mean = out$mean, sd = out$sd)
}

#' Correct the ascertained CFR for outcome-dependent ascertainment
#'
#' Shifts the logit-scale CFR draws by `-log(r)`; `r` = 1 leaves the CFR
#' unchanged. See [summarise_cfr()] Details for the rationale.
#' @param logit_cfr Logit-scale CFR draws.
#' @param ascertainment_ratio Ratio `r` of the ascertainment probability of
#'   fatal to non-fatal cases.
#' @return CFR draws on the (0, 1) scale.
#' @noRd
.ascertainment_adjust <- function(logit_cfr, ascertainment_ratio) {
  stats::plogis(logit_cfr - log(ascertainment_ratio))
}

# Does the prob sub-formula carry predictors beyond an intercept?
.prob_is_grouped <- function(object) {
  cf <- object$formula$pforms$prob
  if (is.null(cf)) {
    return(FALSE)
  }
  tt <- stats::terms(cf)
  length(attr(tt, "term.labels")) > 0L || attr(tt, "intercept") == 0L
}

# Per-group prob draws for a `prob ~ group` fit: one column per distinct
# combination of the (factor/character) prob predictors, labelled by it.
# Predicts the prob dpar on the fitted rows (parameterisation-agnostic,
# includes any group-level effects), then applies the ascertainment shift.
.prob_group_draws <- function(object, ascertainment_ratio) {
  vars <- setdiff(all.vars(object$formula$pforms$prob), "prob")
  dat <- object$data
  discrete <- all(vapply(
    dat[vars],
    function(x) is.factor(x) || is.character(x) || is.logical(x),
    logical(1)
  ))
  if (!discrete) {
    stop("summarise_cfr() reports per-group CFRs for factor or character ",
      "`prob` predictors; for a continuous predictor use ",
      "brms::posterior_epred() ",
      "with a newdata grid.",
      call. = FALSE
    )
  }
  ep <- brms::posterior_epred(object, dpar = "prob")
  ep <- stats::plogis(stats::qlogis(ep) - log(ascertainment_ratio))
  key <- interaction(dat[vars], drop = TRUE, sep = ".")
  reps <- which(!duplicated(key))
  labs <- as.character(key)[reps]
  o <- order(labs)
  mat <- ep[, reps[o], drop = FALSE]
  colnames(mat) <- paste0("prob[", labs[o], "]")
  mat
}

.cfr_quantities <- function(object, ascertainment_ratio = 1) {
  info <- .cfr_info(object)
  dr <- posterior::as_draws_df(object)
  grouped <- .prob_is_grouped(object)
  if (!grouped && !"b_prob_Intercept" %in% posterior::variables(dr)) {
    stop("summarise_cfr() needs an intercept-only or `prob ~ group` fit.",
      call. = FALSE
    )
  }
  d <- .delay_summaries(dr, info$family)
  res <- if (grouped) {
    as.data.frame(
      .prob_group_draws(object, ascertainment_ratio),
      check.names = FALSE
    )
  } else {
    data.frame(
      prob = .ascertainment_adjust(
        dr[["b_prob_Intercept"]],
        ascertainment_ratio
      )
    )
  }
  res$delay_mean <- d$mean
  res$delay_sd <- d$sd
  if (isTRUE(info$use_recovery)) {
    r <- .delay_summaries(dr, info$recovery_family, prefix = "r")
    res$recovery_mean <- r$mean
    res$recovery_sd <- r$sd
  }
  for (dpar in info$loss_dpars) {
    nm <- c(loss = "loss", dloss = "loss_death", rloss = "loss_recovery")[dpar]
    res[[nm]] <- stats::plogis(dr[[paste0("b_", dpar, "_Intercept")]])
  }
  # A grouped fit's cfr columns come from posterior_epred, which returns draws
  # in as_draws_df order, so they line up with these chain/iteration ids.
  res$.chain <- dr$.chain
  res$.iteration <- dr$.iteration
  res$.draw <- dr$.draw
  posterior::as_draws_df(res)
}

#' Summarise a mixture-cure CFR fit
#'
#' Reports the corrected CFR and the onset-to-death delay (mean and sd, in days)
#' as posterior quantiles with convergence diagnostics (`rhat`, `ess_bulk`). A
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
#' For a `prob ~ group` fit the CFR varies by group, so one `prob[<group>]` row
#' is reported per group (grouping predictors must be factors or characters),
#' and the `cfr_low_information` flag is `NA` (only defined for a single CFR).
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
#' @param probs Quantiles to report.
#' @param info_tol Low-information threshold: flag when the CFR posterior sd is
#'   more than this fraction of the prior sd. Defaults to 0.9.
#' @param ascertainment_ratio Ratio `r` of the ascertainment probability of
#'   fatal to non-fatal cases (see Details). A single positive number; defaults
#'   to 1 (no correction).
#' @return A data frame with one row per quantity: `prob` (or one
#'   `prob[<group>]` row per group for a `prob ~ group` fit), `delay_mean` and
#'   `delay_sd`, `recovery_mean` and `recovery_sd` for a two-outcome fit, and
#'   `loss` (or `loss_death` and `loss_recovery`) for a fit with
#'   `loss`. It carries `naive_cfr`, `n_cases`, `n_deaths`,
#'   `cfr_prior_sd`, `cfr_low_information` and `ascertainment_ratio`
#'   attributes.
#' @family fit
#' @examples
#' \dontrun{
#' ll <- simulate_linelist(
#'   n = 500, cfr = 0.4, delay = distspec::LogNormal(2.4, 0.5)
#' )
#' d <- prepare_cfr_data(ll, obs_time = max(ll$onset_date) - 5)
#' fit <- epidist::epidist(as_epidist_cure_model(d), chains = 2, cores = 2)
#' summarise_cfr(fit)
#' # fatal cases twice as likely to be ascertained as non-fatal ones
#' summarise_cfr(fit, ascertainment_ratio = 2)
#' }
#' @export
summarise_cfr <- function(object, probs = c(0.025, 0.5, 0.975),
                          info_tol = 0.9, ascertainment_ratio = 1) {
  if (!is.numeric(ascertainment_ratio) || length(ascertainment_ratio) != 1 ||
        !is.finite(ascertainment_ratio) || ascertainment_ratio <= 0) {
    stop("`ascertainment_ratio` must be a single positive number.",
      call. = FALSE
    )
  }
  qs <- .cfr_quantities(object, ascertainment_ratio)
  qcols <- paste0("q", probs * 100)
  sm <- posterior::summarise_draws(
    qs,
    mean = mean,
    stats::setNames(lapply(probs, function(p) {
      function(x) stats::quantile(x, p, names = FALSE)
    }), qcols),
    rhat = posterior::rhat, ess_bulk = posterior::ess_bulk
  )
  out <- as.data.frame(sm)
  names(out)[1] <- "quantity"

  # Weak identification is a single-CFR diagnostic: undo the shift and measure
  # the CFR spread on the fitted (r = 1) scale against the r = 1 prior sd.
  # It is not defined for a grouped fit, where the CFR varies by group.
  prior_sd <- .prob_prior_sd(object$prior)
  low_info <- NA
  if ("prob" %in% posterior::variables(qs)) {
    prob_obs <- stats::plogis(
      stats::qlogis(posterior::extract_variable(qs, "prob")) +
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
  out
}

#' Prior sd of `prob` implied by a logit-scale Normal prior on its intercept
#'
#' Integrates the (0, 1)-scale sd from the `prob` intercept prior so
#' [summarise_cfr()] can flag when the posterior is barely tighter than the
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
    stats::integrate(
      function(x) stats::plogis(x)^k * stats::dnorm(x, m_mean, m_sd),
      -Inf, Inf
    )$value
  }
  sqrt(moment(2) - moment(1)^2)
}
