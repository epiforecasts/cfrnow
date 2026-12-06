#' Real-time CFR as an `epidist` mixture-cure model
#'
#' `cfrnow` registers a mixture-cure survival model as an [epidist::epidist()]
#' model type. Each case is fatal with probability `prob` and, when fatal, dies
#' at an onset-to-death delay; cases still alive at the observation cut-off are
#' right-censored, which corrects the downward bias of the naive deaths / cases
#' ratio in real time. Because the model is an `epidist` subclass, `prob` and
#' the delay both take `brms` formulas, e.g.
#' `epidist(data, bf(mu ~ 1, prob ~ age), family = lognormal())`. `prob` is a
#' CFR when the line list runs from onset to death; the same model fits a
#' hospital fatality ratio or other outcome probability for a differently
#' defined line list.
#'
#' With recorded recoveries, the fit becomes a two-outcome mixture-cure model
#' that also times recoveries: a non-fatal case recovers at a second delay, so a
#' recovered case contributes `(1 - prob) f_R(r)` and an unresolved case
#' `prob (1 - F_D(t)) + (1 - prob)(1 - F_R(t))`. The recovery delay may use a
#' different family from the death delay.
#'
#' The delay distribution's location is `mu` (as `epidist` expects); the cure
#' probability `prob` is an additional dpar with a logit link. Supported delay
#' families are `lognormal()`, `Gamma(link = "log")` and `weibull()`.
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

#' Build an `epidist_cure_model` from a line list or `prepare_cfr_data()` output
#'
#' Produces the one-row-per-case data frame the model needs: `y` (a delay for
#' deaths and recoveries, the follow-up time for survivors), an `outcome` code,
#' and the primary (`pwindow`) and secondary (`swindow`) censoring widths.
#' Fit it with [epidist::epidist()].
#'
#' The data set the observation model.
#' Recorded recoveries give the two-outcome model, which times them with a
#' second delay.
#' Cases still unresolved at their cut-off are right-censored.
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
#' `delay_max` and `recovery_max` truncate the delays.
#' Recorded delays then run from 0 to `max - 1` days.
#'
#' @param data Either the list returned by [prepare_cfr_data()] or a data frame
#'   already carrying `y`, `outcome`, `pwindow` and `swindow`, and optionally
#'   `n`, the number of cases each row stands for (1 when absent).
#' @param recovery_family The family of the onset-to-recovery delay, used when
#'   the data have recorded recoveries.
#'   `NULL`, the default, uses the family of the death delay.
#' @param loss Which outcomes may be lost to follow-up: `"none"` (the default),
#'   `"shared"`, `"death"`, `"recovery"` or `"both"`.
#' @param delay_max,recovery_max Upper bounds, in days, of the death and
#'   recovery delays.
#'   `Inf`, the default, leaves the delay unbounded.
#' @return A data frame of class `epidist_cure_model`.
#' @family cure_model
#' @examples
#' ll <- simulate_linelist(
#'   n = 100, cfr = 0.4, delay = distspec::LogNormal(2.4, 0.5)
#' )
#' d <- prepare_cfr_data(ll, obs_time = max(ll$onset_date) - 5)
#' cure <- as_epidist_cure_model(d)
#' head(cure)
#' table(cure$outcome)
#' @export
as_epidist_cure_model <- function(data, recovery_family = NULL,
                                  loss = c(
                                    "none", "shared", "death", "recovery",
                                    "both"
                                  ),
                                  delay_max = Inf, recovery_max = Inf) {
  if (inherits(data, "cfrnow_data")) {
    data <- data$cases # one row per kept case
  }
  loss <- match.arg(loss)
  data <- as.data.frame(data)
  # how many cases each row stands for
  if (is.null(data$n)) data$n <- 1L
  class(data) <- c("epidist_cure_model", "data.frame")
  assert_epidist(data)
  use_recovery <- any(data$outcome == .CURE_RECOVERY)
  attr(data, "use_recovery") <- use_recovery
  if (use_recovery && !is.null(recovery_family)) {
    attr(data, "recovery_family") <- .as_delay_family(recovery_family)
  }
  attr(data, "delay_max") <- .delay_max(delay_max)
  attr(data, "recovery_max") <- .delay_max(recovery_max)
  parts <- .loss_parts(loss)
  attr(data, "loss_parts") <- parts
  attr(data, "loss_dpars") <- unique(setdiff(unlist(parts), "0"))
  if (loss != "none") .assert_loss_identified(data, loss)
  .assert_within_max(data, unresolved = loss == "none")
  data
}


# A delay family as epidist builds it, from a family object, a family
# function such as `lognormal` or a name such as "lognormal".
.as_delay_family <- function(family) {
  family <- epidist::epidist_family(family = family)
  .assert_delay_family(family, "recovery delay")
  family
}

# A delay's upper bound as a positive whole number of days, or Inf.
.delay_max <- function(mx) {
  checkmate::assert_number(mx, lower = 0)
  if (mx <= 0) {
    stop("a delay's max must be a positive number of days.", call. = FALSE)
  }
  ceiling(mx)
}

# The Stan expression for each half's loss probability: a dpar name, or "0"
# when that outcome is never lost.
.loss_parts <- function(loss) {
  switch(loss,
    none = list(death = "0", recovery = "0"),
    shared = list(death = "loss", recovery = "loss"),
    death = list(death = "dloss", recovery = "0"),
    recovery = list(death = "0", recovery = "rloss"),
    both = list(death = "dloss", recovery = "rloss")
  )
}

# Is this half of the loss specification switched off?
.loss_is_off <- function(part) {
  identical(part, "0")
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
    stop("`loss` needs cases that are still unresolved at the cut-off; ",
      "this data has none (a retrospective fit records every outcome).",
      call. = FALSE
    )
  }
  if (!isTRUE(attr(data, "use_recovery"))) {
    stop("`loss` needs recorded recoveries: without them a lost case cannot ",
      "be told apart from a survivor who has not yet resolved, so the loss ",
      "estimate is pulled towards 0.",
      call. = FALSE
    )
  }
  if (loss == "both") {
    warning("`loss = \"both\"` estimates a loss probability for deaths and ",
      "for recoveries, which the data cannot tell apart: the split follows ",
      "the priors. Treat the fit as a sensitivity analysis, or fix one of ",
      "them.",
      call. = FALSE
    )
  }
  invisible(TRUE)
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
    sum(data$outcome == code & data$y + data$swindow > mx)
  }
  n_death <- too_long(.CURE_DEATH, delay_max)
  if (n_death > 0) {
    stop(n_death, " death(s) with an onset-to-death delay that `delay_max` (",
      delay_max, " days) gives no probability. Raise it, or drop those ",
      "records as data errors.",
      call. = FALSE
    )
  }
  n_recovery <- too_long(.CURE_RECOVERY, recovery_max)
  if (n_recovery > 0) {
    stop(n_recovery, " recovery(ies) with an onset-to-recovery delay that ",
      "`recovery_max` (", recovery_max, " days) gives no probability. Raise ",
      "it, or drop those records as data errors.",
      call. = FALSE
    )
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
    stop(n_cens, " case(s) still unresolved at or past the delays' max (",
      unresolved_max, " days), which the model gives zero probability. ",
      "Drop them, or record them as resolved non-deaths.",
      call. = FALSE
    )
  }
  invisible(TRUE)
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
  invisible(NULL)
}

# Per-dpar links for a delay family: mu from the family, other (positive) params
# default to log when the base family carried no explicit link.
.delay_links <- function(family) {
  other <- setdiff(family$dpars, "mu")
  ol <- vapply(other, function(dp) {
    l <- family[[paste0("link_", dp)]]
    if (is.null(l) || !nzchar(l)) "log" else l
  }, character(1))
  c(family$link, ol)
}

.assert_delay_family <- function(family, what = "delay") {
  if (!family$family %in% c("lognormal", "gamma", "weibull")) {
    stop("cfrnow supports lognormal(), Gamma() and Weibull() ", what, "s only.",
      call. = FALSE
    )
  }
  if (family$family == "gamma" && !identical(family$link, "log")) {
    stop("A gamma ", what, " needs a log link: use Gamma(link = \"log\").",
      call. = FALSE
    )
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
    dpars <- c(dpars, paste0("r", rfam$dpars)) # recovery: own family
    links <- c(links, .delay_links(rfam))
  }
  loss_dpars <- attr(data, "loss_dpars")
  if (length(loss_dpars) > 0) {
    # last, so the delay / recovery split still holds
    dpars <- c(dpars, loss_dpars)
    links <- c(links, rep("logit", length(loss_dpars)))
  }
  fam <- brms::custom_family(
    paste0("cfrnow_", family$family),
    dpars = dpars, links = links, type = "int",
    vars = c("vreal1[n]", "vreal2[n]", "vreal3[n]", "primary_params"),
    loop = TRUE,
    log_lik = function(i, prep, ...) rep(NA_real_, prep$ndraws),
    posterior_predict = function(i, prep, ...) rep(NA_real_, prep$ndraws)
  )
  fam$cfrnow <- .cfr_meta(data, family)
  class(fam) <- c("cfrnow_family", class(fam))
  fam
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
  list(name = name, dpars = brms::brmsfamily(name)$dpars)
}

# What post-processing needs to know about the data a fit came from, kept with
# the family so it travels with the fit. The fit itself sees one row per
# pattern of cases, so the cases are kept too.
.cfr_meta <- function(data, family) {
  use_recovery <- isTRUE(attr(data, "use_recovery"))
  rfam <- attr(data, "recovery_family") %||% family
  cases <- as.data.frame(data)
  list(
    family = family$family,
    use_recovery = use_recovery,
    recovery_family = if (use_recovery) rfam$family else NA_character_,
    delay_max = attr(data, "delay_max") %||% Inf,
    recovery_max = attr(data, "recovery_max") %||% Inf,
    loss_parts = attr(data, "loss_parts") %||% .loss_parts("none"),
    loss_dpars = attr(data, "loss_dpars") %||% character(),
    cases = cases
  )
}

# The cfrnow metadata of a fit. `cases` holds the cases brms kept (it drops
# those with a missing covariate), and `row` the row of the fitted data that
# each of them was aggregated into.
.cfr_info <- function(object) {
  info <- if (inherits(object, "brmsfit")) object$family$cfrnow
  if (is.null(info)) {
    stop("`object` must be a cfrnow model fitted with epidist::epidist().",
      call. = FALSE
    )
  }
  cols <- intersect(setdiff(names(object$data), "n"), names(info$cases))
  pattern <- match(
    .cure_key(info$cases, cols), .cure_key(object$data, cols)
  )
  info$cases <- info$cases[!is.na(pattern), , drop = FALSE]
  info$row <- pattern[!is.na(pattern)]
  info$use_loss <- length(info$loss_dpars) > 0
  info
}

#' @method epidist_formula_model epidist_cure_model
#' @export
epidist_formula_model.epidist_cure_model <- function(data, formula, ...) {
  stats::update(formula, y | weights(n) + vreal(outcome, pwindow, swindow) ~ .)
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
  agg
}

# The columns every cure model row carries.
.cure_cols <- function() c("y", "outcome", "pwindow", "swindow")

# One string per row identifying its values in `cols`, NA included.
.cure_key <- function(data, cols) {
  do.call(paste, c(lapply(as.data.frame(data)[cols], as.character), sep = "\r"))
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
    "normal(0, 1.7)", class = prob_class, dpar = "prob"
  )
  for (dp in attr(data, "loss_dpars")) {
    prior <- prior + brms::prior_string(
      "normal(0, 1.7)", class = "Intercept", dpar = dp
    )
  }
  recovery <- .recovery_prior(data, formula)
  if (!is.null(recovery)) {
    prior <- prior + recovery
  }
  prior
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
  prior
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
  isTRUE(as.logical(attr(stats::terms(prob_form), "intercept")))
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
  code
}

# Template holes for loss to follow-up. `parts` gives the Stan expression for
# each half's loss probability (a dpar name, or a literal for a fixed one), and
# "0" switches that half off, leaving the code it generates as it was before
# loss was modelled. A recorded outcome also says the case was kept; an
# unresolved case is a mixture over being lost and being genuinely unresolved.
.loss_holes <- function(parts, dpars, use_recovery) {
  parts <- parts %||% list(death = "0", recovery = "0")
  kept <- function(part) {
    if (.loss_is_off(part)) "" else sprintf("log1m(%s) + ", part)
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
  list(
    loss_pars = if (length(dpars) == 0) {
      ""
    } else {
      paste0(toString(paste0("real ", dpars)), ", ")
    },
    death_kept = kept(parts$death),
    recovery_kept = kept(parts$recovery),
    unresolved_terms = paste(mixture, collapse = ",\n        ")
  )
}

# A delay's upper truncation as Stan code. distspec truncates a delay at its
# `max`, giving recorded delays of 0 to `max - 1` days, so the likelihood
# normalises over the same support.
.stan_upper <- function(delay_max) {
  if (is.null(delay_max) || is.infinite(delay_max)) {
    return("positive_infinity()")
  }
  sprintf("%.8f", delay_max)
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
  list(
    recovery_pars = toString(paste0("real ", recovery_dpars)),
    recovery_id = rid,
    recovery_reparam = reparam,
    recovery_upper = .stan_upper(recovery_max)
  )
}

#' @method epidist_stancode epidist_cure_model
#' @export
epidist_stancode.epidist_cure_model <- function(data, family, formula, ...) {
  family_name <- sub("^cfrnow_", "", family$name)
  loss_dpars <- intersect(c("loss", "dloss", "rloss"), family$dpars)
  dpars <- setdiff(family$dpars, loss_dpars) # loss sits after the delay dpars
  prob_pos <- match("prob", dpars)
  delay_dpars <- dpars[seq_len(prob_pos - 1)]
  use_recovery <- prob_pos < length(dpars)

  holes <- c(
    .loss_holes(attr(data, "loss_parts"), loss_dpars, use_recovery),
    list(
      family = family_name,
      death_pars = toString(paste0("real ", delay_dpars)),
      death_id = primarycensored::pcd_stan_dist_id(family_name, type = "delay"),
      death_reparam = family$param,
      primary = epidist::epidist_primary_stancode("uniform"),
      death_upper = .stan_upper(attr(data, "delay_max"))
    )
  )
  template <- "cure_lpmf_death.stan"
  if (use_recovery) {
    recovery_dpars <- dpars[(prob_pos + 1):length(dpars)]
    holes <- c(holes, .recovery_holes(
      family, attr(data, "recovery_family"),
      recovery_dpars, attr(data, "recovery_max")
    ))
    template <- "cure_lpmf_two_outcome.stan"
  }
  lpmf <- .fill_stan_template(template, holes)

  brms::stanvar(
    scode = .pcd_stan_functions(),
    block = "functions"
  ) +
    brms::stanvar(scode = lpmf, block = "functions") +
    # pll_args passes it on to the likelihood when brms threads it with
    # reduce_sum.
    brms::stanvar(
      scode = "array[0] real primary_params;", block = "parameters",
      pll_args = "array[] real primary_params"
    )
}

# The primarycensored Stan functions, as plain Stan code. By default
# primarycensored declares some functions for a C++ header (`cpp = TRUE`);
# cfrnow passes no header, so it asks for the Stan versions.
.pcd_stan_functions <- function() {
  primarycensored::pcd_load_stan_functions(cpp = FALSE)
}
