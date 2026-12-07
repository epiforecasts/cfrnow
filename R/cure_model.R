#' Real-time CFR as an `epidist` mixture-cure model
#'
#' `cfrnow` registers a mixture-cure survival model as an [epidist::epidist()]
#' model type.
#' Each case is fatal with probability `prob` and, when fatal, dies after a
#' delay.
#' Build the data with [as_epidist_cure_model()], which describes the model.
#'
#' @name cfrnow-cure-model
#' @keywords internal
NULL

# Outcome codes carried in the `outcome` vreal (match cfrnow's likelihood):
#   1 = observed death (timed)       -> log(prob) + death delay density
#   2 = recorded recovery (timed)    -> log1m(prob) + recovery delay density
#   3 = resolved non-death (untimed) -> log1m(prob)  (cure factor)
#   0 = censored survivor            -> death-only: log1m(prob F_D(t));
#                                       two-outcome: log_sum_exp mixture
.CURE_DEATH <- 1
.CURE_RECOVERY <- 2
.CURE_RESOLVED <- 3
.CURE_CENSORED <- 0

#' Prepare a line list for the cure model
#'
#' Turns a line list into the data the cure model is fitted to, one row per
#' case, as other `epidist` model constructors do.
#' Fit it with [epidist::epidist()].
#'
#' The line list has one row per case with an `onset_date` and a
#' `death_date` (`NA` for a case that has not died).
#' Use the date a death was notified, so the censoring absorbs any reporting
#' lag.
#' An optional `recovery_date` records non-fatal recoveries, and optional
#' `onset_lower` and `onset_upper` give an onset window where the onset is
#' uncertain.
#' Other columns are kept, so they can be used in formulas.
#'
#' Each case is classified at its cut-off, `obs_time`:
#' - A death on or before the cut-off is an observed death, with its
#'   onset-to-death delay.
#' - A recovery on or before the cut-off is a recorded recovery, with its
#'   onset-to-recovery delay.
#'   Recorded recoveries give the two-outcome model, which times them with a
#'   second delay.
#' - Any other case is unresolved and is right-censored at its follow-up, the
#'   days from its onset to the cut-off.
#'   With `obs_time = NULL` every case is treated as not truncated, so an
#'   unresolved case is a known survivor.
#' - A case whose onset is after its cut-off is not yet known and is
#'   excluded with a message.
#' - A record with no onset, an inverted onset window, a death before onset
#'   or a recovery before onset is dropped with a warning.
#'
#' The returned data frame has `y` (the delay for deaths and recoveries, the
#' follow-up for unresolved cases), an `outcome` code, the primary
#' (`pwindow`) and secondary (`swindow`) censoring windows, `onset`,
#' `obs_time` and `follow_up`.
#'
#' `loss` adds a probability that a case is lost to follow-up, so its outcome
#' never reaches the line list.
#' It needs recorded recoveries and cases still unresolved at the cut-off.
#' `"shared"` gives one probability for both outcomes.
#' `"recovery"` lets only recoveries be lost, for when every death is recorded,
#' and `"death"` the reverse.
#' `"both"` gives each outcome its own probability.
#' The data cannot separate those two, so the priors decide the split and a
#' warning is raised.
#' Fix a loss probability with a `constant()` prior on its intercept.
#'
#' `max_delay` truncates the delays.
#' Recorded delays then run from 0 to `max_delay - 1` days.
#'
#' @param data A line list, as described in Details, or a data frame already
#'   carrying `y`, `outcome`, `pwindow` and `swindow`, and optionally `n`, the
#'   number of cases each row stands for (1 when absent).
#' @param obs_time The cut-off: a single date, one date per row, or the name
#'   of a column of per-case dates, for data that reach the analyst at
#'   different times by site.
#'   `NULL`, the default, treats every case as not truncated.
#' @param last_contact_date Optional name of a column holding the last date a
#'   case was known to be alive and unresolved.
#'   Such a case is censored there instead of at its cut-off.
#'   `NA` means followed to the cut-off.
#'   It is ignored for a case whose death or recovery was recorded.
#' @param recovery_family The family of the onset-to-recovery delay, used when
#'   the data have recorded recoveries.
#'   `NULL`, the default, uses the family of the death delay.
#' @param loss Which outcomes may be lost to follow-up: `"none"` (the default),
#'   `"shared"`, `"death"`, `"recovery"` or `"both"`.
#' @param primary The distribution of the primary event within its censoring
#'   window: `"uniform"`, the default, or `"expgrowth"`, which tilts it with
#'   the growth rate estimated as the `pgrowth` distributional parameter.
#'   As in [epidist::as_epidist_marginal_model()].
#' @param max_delay Upper bound, in days, of the delays: one value for both,
#'   or a vector named by delay, `death` and `recovery`, as
#'   `c(death = 60, recovery = 90)`.
#'   A delay left out, or `Inf`, the default, is unbounded.
#' @return A data frame of class `epidist_cure_model`.
#' @family cure_model
#' @examples
#' ll <- simulate_linelist(
#'   n = 100, cfr = 0.4, mean = 12.49, sd = 6.64
#' )
#' cure <- as_epidist_cure_model(ll, obs_time = max(ll$onset_date) - 5)
#' head(cure)
#' table(cure$outcome)
#' @export
as_epidist_cure_model <- function(data, obs_time = NULL,
                                  last_contact_date = NULL,
                                  recovery_family = NULL,
                                  loss = c(
                                    "none", "shared", "death", "recovery",
                                    "both"
                                  ),
                                  max_delay = Inf,
                                  primary = c("uniform", "expgrowth")) {
  primary <- match.arg(primary)
  if (any(c("onset_date", "death_date") %in% names(data))) {
    data <- .cure_cases(data, obs_time, last_contact_date)
    if (nrow(data) == 0) {
      cli::cli_abort("The line list has no usable cases.")
    }
  } else if (!is.null(obs_time) || !is.null(last_contact_date)) {
    cli::cli_abort(paste0(
      "`obs_time` and `last_contact_date` apply to a line list with an ",
      "`onset_date` column."
    ))
  }
  loss <- match.arg(loss)
  data <- new_epidist_cure_model(
    data,
    recovery_family = recovery_family, loss = loss, max_delay = max_delay,
    primary = primary
  )
  assert_epidist(data)
  if (loss != "none") .assert_loss_identified(data, loss)
  .assert_within_max(data, unresolved = loss == "none")
  return(data)
}

#' Class constructor for `epidist_cure_model` objects
#'
#' Sets the class and the model settings of data already carrying the cure
#' model's columns.
#' [as_epidist_cure_model()] calls it, and checks the result.
#'
#' @param data A data frame with `y`, `outcome`, `pwindow` and `swindow`, and
#'   optionally `n`.
#' @inheritParams as_epidist_cure_model
#' @return A data frame of class `epidist_cure_model`.
#' @family cure_model
#' @export
new_epidist_cure_model <- function(data, recovery_family = NULL,
                                   loss = c(
                                     "none", "shared", "death", "recovery",
                                     "both"
                                   ),
                                   max_delay = Inf,
                                   primary = c("uniform", "expgrowth")) {
  loss <- match.arg(loss)
  primary <- match.arg(primary)
  data <- as.data.frame(data)
  if (is.null(data$n)) data$n <- 1L
  class(data) <- c("epidist_cure_model", "data.frame")
  use_recovery <- any(data$outcome == .CURE_RECOVERY)
  attr(data, "use_recovery") <- use_recovery
  if (!is.null(recovery_family)) {
    recovery_family <- .as_delay_family(recovery_family)
    if (use_recovery) attr(data, "recovery_family") <- recovery_family
  }
  max_delay <- .max_delays(max_delay)
  attr(data, "delay_max") <- max_delay[["death"]]
  attr(data, "recovery_max") <- max_delay[["recovery"]]
  parts <- .loss_parts(loss)
  attr(data, "loss_parts") <- parts
  attr(data, "loss_dpars") <- unique(setdiff(unlist(parts), "0"))
  attr(data, "primary") <- primary
  return(data)
}

#' Check whether an object is an `epidist_cure_model`
#'
#' @param data An object.
#' @return `TRUE` if `data` has class `epidist_cure_model`, else `FALSE`.
#' @family cure_model
#' @export
#' @examples
#' ll <- simulate_linelist(
#'   n = 100, cfr = 0.4, mean = 12.49, sd = 6.64
#' )
#' is_epidist_cure_model(as_epidist_cure_model(ll))
#' is_epidist_cure_model(ll)
is_epidist_cure_model <- function(data) {
  return(inherits(data, "epidist_cure_model"))
}

# The death and recovery delays' bounds from `max_delay`: one value for both,
# or a vector named by delay, with Inf for a delay left out.
.max_delays <- function(max_delay) {
  checkmate::assert_numeric(max_delay,
    min.len = 1, max.len = 2,
    any.missing = FALSE
  )
  delays <- c("death", "recovery")
  if (is.null(names(max_delay))) {
    checkmate::assert_number(max_delay)
    max_delay <- stats::setNames(rep(max_delay, 2), delays)
  } else {
    checkmate::assert_names(names(max_delay), subset.of = delays)
    max_delay <- c(max_delay, stats::setNames(
      rep(Inf, 2), delays
    ))[delays]
  }
  return(vapply(max_delay, .delay_max, numeric(1)))
}


# A delay family as epidist builds it, from a family object, a family
# function such as `lognormal` or a name such as "lognormal".
.as_delay_family <- function(family) {
  family <- epidist::epidist_family(family = family)
  .assert_delay_family(family, "recovery delay")
  return(family)
}

# A delay's upper bound as a positive whole number of days, or Inf.
.delay_max <- function(mx) {
  checkmate::assert_number(mx, lower = .Machine$double.eps)
  return(ceiling(mx))
}

# The Stan expression for each half's loss probability: a dpar name, or "0"
# when that outcome is never lost.
.loss_parts <- function(loss) {
  switch(loss,
    none = return(list(death = "0", recovery = "0")),
    shared = return(list(death = "loss", recovery = "loss")),
    death = return(list(death = "dloss", recovery = "0")),
    recovery = return(list(death = "0", recovery = "rloss")),
    both = return(list(death = "dloss", recovery = "rloss"))
  )
}

# Is this half of the loss specification switched off?
.loss_is_off <- function(part) {
  return(identical(part, "0"))
}

#' Check that a loss-to-follow-up probability can be estimated
#'
#' Cases that stay unresolved separate loss from the outcome probability, so
#' data with none of them cannot estimate it. Timed recoveries separate the
#' two further. Without them only the product of `prob` and the chance of
#' being kept is identified. Letting both outcomes be lost at their own rate
#' leaves one parameter unidentified, and the priors decide the split.
#' @param data An `epidist_cure_model`.
#' @param loss The `loss` argument of [as_epidist_cure_model()].
#' @return `TRUE`, invisibly.
#' @noRd
.assert_loss_identified <- function(data, loss) {
  if (!any(data$outcome == .CURE_CENSORED)) {
    cli::cli_abort(paste0(
      "`loss` needs cases that are still unresolved at the cut-off; this ",
      "data has none (a retrospective fit records every outcome)."
    ))
  }
  if (!isTRUE(attr(data, "use_recovery"))) {
    cli::cli_abort(paste0(
      "`loss` needs recorded recoveries: without them a lost case cannot be ",
      "told apart from a survivor who has not yet resolved, so the loss ",
      "estimate is pulled towards 0."
    ))
  }
  if (loss == "both") {
    cli::cli_warn(paste0(
      "`loss = \"both\"` estimates a loss probability for deaths and for ",
      "recoveries, which the data cannot tell apart: the split follows the ",
      "priors. Treat the fit as a sensitivity analysis, or fix one of them."
    ))
  }
  return(invisible(TRUE))
}

#' Check the data against the delays' upper bounds
#'
#' A bounded delay gives zero probability to anything longer than its max, so
#' a recorded delay past the bound, or a case still unresolved past every bound
#' that applies to it, cannot have come from the model and would make the fit
#' fail inside Stan. Stop with a message naming the cases instead.
#' @param data An `epidist_cure_model`.
#' @param unresolved Whether to check the cases with no outcome. A fit that
#'   models loss to follow-up explains those, so only the recorded delays are
#'   checked.
#' @return `TRUE`, invisibly.
#' @noRd
.assert_within_max <- function(data, unresolved = TRUE) {
  delay_max <- attr(data, "delay_max")
  recovery_max <- attr(data, "recovery_max")
  # primarycensored rejects a delay whose secondary window closes past the
  # bound, so the usable range is y + swindow <= max
  too_long <- function(code, mx) {
    return(sum(data$outcome == code & data$y + data$swindow > mx))
  }
  n_death <- too_long(.CURE_DEATH, delay_max)
  if (n_death > 0) {
    cli::cli_abort(paste0(
      "{n_death} death(s) with an onset-to-death delay that `max_delay` ",
      "({delay_max} days) gives no probability. Raise it, or drop those ",
      "records as data errors."
    ))
  }
  n_recovery <- too_long(.CURE_RECOVERY, recovery_max)
  if (n_recovery > 0) {
    cli::cli_abort(paste0(
      "{n_recovery} recovery(ies) with an onset-to-recovery delay that ",
      "`max_delay` ({recovery_max} days) gives no probability. Raise it, or ",
      "drop those records as data errors."
    ))
  }
  if (!unresolved) {
    return(invisible(TRUE))
  }
  # A censored case must still be able to resolve: it needs at least one of the
  # outcomes it could still have to remain possible beyond its follow-up.
  unresolved_max <- if (isTRUE(attr(data, "use_recovery"))) {
    max(delay_max, recovery_max)
  } else {
    # death-only: an unresolved case may always be a survivor
    Inf
  }
  n_cens <- sum(data$outcome == .CURE_CENSORED & data$y >= unresolved_max)
  if (n_cens > 0) {
    cli::cli_abort(paste0(
      "{n_cens} case(s) still unresolved at or past the delays' max ",
      "({unresolved_max} days), which the model gives zero probability. Drop ",
      "them, or record them as resolved non-deaths."
    ))
  }
  return(invisible(TRUE))
}

#' @method assert_epidist epidist_cure_model
#' @export
assert_epidist.epidist_cure_model <- function(data, ...) {
  cols <- c("y", "outcome", "pwindow", "swindow")
  codes <- c(.CURE_DEATH, .CURE_RECOVERY, .CURE_RESOLVED, .CURE_CENSORED)
  checkmate::assert_data_frame(data)
  checkmate::assert_names(names(data), must.include = cols)
  checkmate::assert_integerish(data$y, lower = 0, any.missing = FALSE)
  checkmate::assert_subset(data$outcome, codes)
  checkmate::assert_numeric(data$pwindow, lower = 0, any.missing = FALSE)
  checkmate::assert_numeric(data$swindow, lower = 0, any.missing = FALSE)
  if ("n" %in% names(data)) {
    checkmate::assert_integerish(data$n, lower = 1, any.missing = FALSE)
  }
  return(invisible(NULL))
}

# Per-dpar links for a delay family: mu from the family, other (positive) params
# default to log when the base family carried no explicit link.
.delay_links <- function(family) {
  other <- setdiff(family$dpars, "mu")
  ol <- vapply(other, function(dp) {
    l <- family[[paste0("link_", dp)]]
    if (is.null(l) || !nzchar(l)) {
      return("log")
    } else {
      return(l)
    }
  }, character(1))
  return(c(family$link, ol))
}

.assert_delay_family <- function(family, what = "delay") {
  if (!family$family %in% c("lognormal", "gamma", "weibull")) {
    cli::cli_abort(
      "cfrnow supports lognormal(), Gamma() and Weibull() {what}s only."
    )
  }
  if (family$family == "gamma" && !identical(family$link, "log")) {
    return(cli::cli_abort(
      "A gamma {what} needs a log link: use Gamma(link = \"log\")."
    ))
  }
}

#' @method epidist_family_model epidist_cure_model
#' @export
epidist_family_model.epidist_cure_model <- function(data, family, ...) {
  .assert_delay_family(family)
  dpars <- c(family$dpars, "prob")
  links <- c(.delay_links(family), "logit")
  if (isTRUE(attr(data, "use_recovery"))) {
    rfam <- attr(data, "recovery_family")
    if (is.null(rfam)) rfam <- family
    .assert_delay_family(rfam, "recovery delay")
    dpars <- c(dpars, paste0("r", rfam$dpars))
    links <- c(links, .delay_links(rfam))
  }
  loss_dpars <- attr(data, "loss_dpars")
  if (length(loss_dpars) > 0) {
    # after the delays, as in the arguments of the cure lpmf
    dpars <- c(dpars, loss_dpars)
    links <- c(links, rep("logit", length(loss_dpars)))
  }
  # the primary event distribution's parameters come last
  primary <- epidist::epidist_primary(.cfr_primary(data))
  dpars <- c(dpars, primary$dpars)
  links <- c(links, primary$links)
  fam <- brms::custom_family(
    paste0("cfrnow_", family$family),
    dpars = dpars, links = links, type = "int",
    vars = c("vreal1[n]", "vreal2[n]", "vreal3[n]", "primary_params"),
    loop = TRUE,
    log_lik = .cfr_log_lik,
    posterior_predict = .cfr_posterior_predict
  )
  fam$cfrnow <- .cfr_meta(data, family)
  class(fam) <- c("cfrnow_family", class(fam))
  return(fam)
}

#' The delay family behind a cfrnow fit
#'
#' Tells epidist which delay distribution a cfrnow fit uses, so its
#' post-processing (for example [epidist::delay_summary_draws()]) works on
#' cfrnow fits without naming the family.
#'
#' @param family The custom family of a cfrnow model.
#' @param ... Not used.
#'
#' @return A list with the delay family `name` and its `dpars`.
#' @family cure_model
#' @exportS3Method epidist::epidist_delay_family
epidist_delay_family.cfrnow_family <- function(family, ...) {
  name <- family$cfrnow$family
  return(list(name = name, dpars = brms::brmsfamily(name)$dpars))
}

# What post-processing needs to know about the data a fit came from, kept with
# the family so it travels with the fit. The fit itself sees one row per
# pattern of cases, so the cases are kept too.
.cfr_meta <- function(data, family) {
  use_recovery <- isTRUE(attr(data, "use_recovery"))
  rfam <- attr(data, "recovery_family") %||% family
  cases <- as.data.frame(data)
  return(list(
    family = family$family,
    use_recovery = use_recovery,
    recovery_family = if (use_recovery) rfam$family else NA_character_,
    delay_max = attr(data, "delay_max") %||% Inf,
    recovery_max = attr(data, "recovery_max") %||% Inf,
    loss_parts = attr(data, "loss_parts") %||% .loss_parts("none"),
    loss_dpars = attr(data, "loss_dpars") %||% character(),
    primary = .cfr_primary(data),
    cases = cases
  ))
}

# The cfrnow metadata of a fit. `cases` holds the cases brms kept (it drops
# those with a missing covariate), and `row` the row of the fitted data that
# each of them was aggregated into.
.cfr_info <- function(object) {
  info <- if (inherits(object, "brmsfit")) object$family$cfrnow
  if (is.null(info)) {
    cli::cli_abort(
      "`object` must be a cfrnow model fitted with epidist::epidist()."
    )
  }
  cols <- intersect(setdiff(names(object$data), "n"), names(info$cases))
  pattern <- match(
    .cure_key(info$cases, cols), .cure_key(object$data, cols)
  )
  info$cases <- info$cases[!is.na(pattern), , drop = FALSE]
  info$row <- pattern[!is.na(pattern)]
  info$use_loss <- length(info$loss_dpars) > 0
  return(info)
}

#' @method epidist_formula_model epidist_cure_model
#' @export
epidist_formula_model.epidist_cure_model <- function(data, formula, ...) {
  return(stats::update(
    formula, y | weights(n) + vreal(outcome, pwindow, swindow) ~ .
  ))
}

#' @method epidist_transform_data_model epidist_cure_model
#' @export
epidist_transform_data_model.epidist_cure_model <- function(data, family,
                                                            formula, ...) {
  # Cases that share their delay, windows, outcome and covariates add the same
  # term to the likelihood, so each pattern is evaluated once and weighted by
  # its count, as in epidist's marginal model.
  covs <- intersect(
    all.vars(brms::brmsterms(formula)$allvars), names(data)
  )
  key_cols <- unique(c(.cure_cols(), setdiff(covs, "n")))
  key <- .cure_key(data, key_cols)
  first <- !duplicated(key)
  agg <- as.data.frame(data)[first, key_cols, drop = FALSE]
  agg$n <- as.vector(tapply(data$n, factor(key, levels = key[first]), sum))
  rownames(agg) <- NULL
  attrs <- attributes(data)
  for (a in setdiff(names(attrs), c("names", "row.names", "class"))) {
    attr(agg, a) <- attrs[[a]]
  }
  class(agg) <- class(data)
  return(agg)
}

# The columns every cure model row carries.
.cure_cols <- function() c("y", "outcome", "pwindow", "swindow")

# One string per row identifying its values in `cols`, NA included.
.cure_key <- function(data, cols) {
  return(do.call(paste, c(
    lapply(as.data.frame(data)[cols], as.character),
    sep = "\r"
  )))
}

#' Default priors of the cure model
#'
#' `prob` and any loss probability get `normal(0, 1.7)` on the logit scale,
#' which is close to uniform on the probability scale.
#' When the `prob` formula drops its intercept, the prior goes on its
#' coefficients.
#' The death delay takes the priors of its family from
#' [epidist::epidist_family_prior()], and the recovery delay those of its own.
#' Replace any of them through the `prior` argument of [epidist::epidist()],
#' for example `prior(constant(2.4), class = "Intercept")` to fix the delay.
#' @inheritParams epidist::epidist_model_prior
#' @param formula The `brms` formula of the model.
#' @param ... Not used.
#' @return A `brmsprior` object.
#' @family cure_model
#' @method epidist_model_prior epidist_cure_model
#' @export
epidist_model_prior.epidist_cure_model <- function(data, formula, ...) {
  prob_class <- if (.prob_has_intercept(formula)) "Intercept" else "b"
  prior <- brms::prior_string(
    "normal(0, 1.7)",
    class = prob_class, dpar = "prob"
  )
  for (dp in attr(data, "loss_dpars")) {
    prior <- prior + brms::prior_string(
      "normal(0, 1.7)",
      class = "Intercept", dpar = dp
    )
  }
  recovery <- .recovery_prior(data, formula)
  if (!is.null(recovery)) {
    prior <- prior + recovery
  }
  return(prior)
}

# The recovery delay's family priors, moved onto its r-prefixed dpars.
.recovery_prior <- function(data, formula) {
  if (!isTRUE(attr(data, "use_recovery"))) {
    return(NULL)
  }
  rfam <- attr(data, "recovery_family") %||%
    .as_delay_family(sub("^cfrnow_", "", formula$family$name))
  prior <- epidist::epidist_family_prior(rfam, formula)
  if (is.null(prior)) {
    return(NULL)
  }
  prior$dpar <- paste0("r", ifelse(nzchar(prior$dpar), prior$dpar, "mu"))
  return(prior)
}

# Does the prob sub-formula carry a population intercept? With no prob
# formula prob is intercept-only.
.prob_has_intercept <- function(formula) {
  prob_form <- if (inherits(formula, "brmsformula")) {
    formula$pforms$prob
  } else {
    NULL
  }
  if (is.null(prob_form)) {
    return(TRUE)
  }
  return(isTRUE(as.logical(attr(stats::terms(prob_form), "intercept"))))
}

# Fill a `<<hole>>` template from inst/stan with a named list of replacements.
# The template's header comment documents the holes for whoever edits the file,
# and filling it in would garble it, so it is dropped from the generated code.
.fill_stan_template <- function(file, holes) {
  path <- system.file("stan", file, package = "cfrnow")
  src <- readLines(path)
  header_end <- grep("*/", src, fixed = TRUE)[1]
  if (!is.na(header_end)) src <- src[-seq_len(header_end)]
  code <- paste(src, collapse = "\n")
  for (nm in names(holes)) {
    code <- gsub(paste0("<<", nm, ">>"), holes[[nm]], code, fixed = TRUE)
  }
  return(code)
}

# Template holes for loss to follow-up. `parts` gives the Stan expression for
# each half's loss probability (a dpar name, or a literal for a fixed one). A
# "0" part switches that half off and adds no loss terms. A recorded outcome
# also says the case was kept. An unresolved case is a mixture over being lost
# and being genuinely unresolved.
.loss_holes <- function(parts, dpars, use_recovery) {
  parts <- parts %||% list(death = "0", recovery = "0")
  kept <- function(part) {
    if (.loss_is_off(part)) {
      return("")
    }
    return(sprintf("log1m(%s) + ", part))
  }
  lost <- function(part) sprintf("log(%s)", part)
  mixture <- c(
    if (!.loss_is_off(parts$death)) {
      sprintf("log(prob) + %s", lost(parts$death))
    },
    if (use_recovery && !.loss_is_off(parts$recovery)) {
      sprintf("log1m(prob) + %s", lost(parts$recovery))
    },
    sprintf("log(prob) + %slog_surv_d", kept(parts$death)),
    if (use_recovery) {
      sprintf("log1m(prob) + %slog_surv_r", kept(parts$recovery))
    }
  )
  return(list(
    loss_pars = if (length(dpars) == 0) {
      ""
    } else {
      paste0(toString(paste0("real ", dpars)), ", ")
    },
    death_kept = kept(parts$death),
    recovery_kept = kept(parts$recovery),
    unresolved_terms = paste(mixture, collapse = ",\n        ")
  ))
}

# The primary event distribution of the model data, uniform when unset.
.cfr_primary <- function(data) {
  return(attr(data, "primary") %||% "uniform")
}

# Declarations of the primary event distribution's parameters in the cure
# lpmf's arguments, each followed by a comma, or empty for none.
.primary_pars <- function(primary) {
  dpars <- epidist::epidist_primary(primary %||% "uniform")$dpars
  if (length(dpars) == 0) {
    return("")
  }
  return(paste0(toString(paste0("real ", dpars)), ", "))
}

# A delay's upper truncation as Stan code. `max_delay` gives recorded delays
# of 0 to `max_delay - 1` days, so the likelihood normalises over the same
# support.
.stan_upper <- function(delay_max) {
  if (is.null(delay_max) || is.infinite(delay_max)) {
    return("positive_infinity()")
  }
  return(sprintf("%.8f", delay_max))
}

# Template holes for the recovery half of a two-outcome fit: its own family's
# parameter declarations, distribution id, and native reparameterisation
# (r-prefixed to match the recovery dpars rmu, rsigma / rshape).
.recovery_holes <- function(family, recovery_family, recovery_dpars,
                            recovery_max) {
  # with no recovery family of its own, the recovery delay takes the death
  # delay's
  rfam <- recovery_family %||%
    brms::brmsfamily(sub("^cfrnow_", "", family$name))
  reparam <- epidist::epidist_family(family = rfam)$param
  for (dp in rfam$dpars) {
    reparam <- gsub(paste0("\\b", dp, "\\b"), paste0("r", dp), reparam)
  }
  rid <- primarycensored::pcd_stan_dist_id(rfam$family, type = "delay")
  return(list(
    recovery_pars = toString(paste0("real ", recovery_dpars)),
    recovery_id = rid,
    recovery_reparam = reparam,
    recovery_upper = .stan_upper(recovery_max)
  ))
}

#' @method epidist_stancode epidist_cure_model
#' @export
epidist_stancode.epidist_cure_model <- function(data, family, formula, ...) {
  # the model's structure comes from the metadata the family carries
  meta <- family$cfrnow
  family_name <- meta$family
  delay_dpars <- brms::brmsfamily(family_name)$dpars
  loss_dpars <- meta$loss_dpars
  use_recovery <- meta$use_recovery

  holes <- c(
    .loss_holes(attr(data, "loss_parts"), loss_dpars, use_recovery),
    list(
      family = family_name,
      death_pars = toString(paste0("real ", delay_dpars)),
      death_id = primarycensored::pcd_stan_dist_id(family_name, type = "delay"),
      death_reparam = family$param,
      primary = epidist::epidist_primary_stancode(meta$primary %||% "uniform"),
      primary_pars = .primary_pars(meta$primary),
      death_upper = .stan_upper(attr(data, "delay_max"))
    )
  )
  template <- "cure_lpmf_death.stan"
  if (use_recovery) {
    recovery_dpars <- paste0(
      "r", brms::brmsfamily(meta$recovery_family)$dpars
    )
    holes <- c(holes, .recovery_holes(
      family, attr(data, "recovery_family"),
      recovery_dpars, attr(data, "recovery_max")
    ))
    template <- "cure_lpmf_two_outcome.stan"
  }
  lpmf <- .fill_stan_template(template, holes)

  return(brms::stanvar(
    scode = .pcd_stan_functions(),
    block = "functions"
  ) +
    brms::stanvar(scode = lpmf, block = "functions") +
    # pll_args passes it on to the likelihood when brms threads it with
    # reduce_sum.
    brms::stanvar(
      scode = "array[0] real primary_params;", block = "parameters",
      pll_args = "array[] real primary_params"
    ))
}

# The primarycensored Stan functions with their Stan bodies (`cpp = FALSE`),
# as epidist loads them, so the code compiles on its own. epidist::epidist()
# adds primarycensored's C++ header on both backends, and the header's
# overloads take precedence over the Stan bodies, so the C++ versions run.
.pcd_stan_functions <- function() {
  return(primarycensored::pcd_load_stan_functions(cpp = FALSE))
}
