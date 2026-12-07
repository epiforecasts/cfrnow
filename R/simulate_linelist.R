#' Simulate a line list for testing and examples
#'
#' Draws onset dates over a window, marks each case fatal with probability
#' `cfr`, and gives fatal cases an onset-to-death delay.
#' With a recovery delay, non-fatal cases get an onset-to-recovery delay and
#' the line list a `recovery_date` column.
#' Each delay is given by its family, as in [epidist::epidist()], and its
#' mean and standard deviation, as in chronodist's `simulate_chronodist()`.
#' The full outcomes are simulated.
#' Pass the result to [as_epidist_cure_model()] with an `obs_time` to see
#' them as they would be at a cut-off.
#'
#' Delays are drawn with [primarycensored::rpcens()], as the likelihood
#' assumes: each case's true onset is uniform within its recorded day, and
#' the event is recorded to the day.
#'
#' @param n Number of cases.
#' @param cfr True case fatality ratio.
#' @param mean,sd Mean and standard deviation of the delays, in days: one
#'   value each for the onset-to-death delay, or vectors named by delay, as
#'   `c(death = 12, recovery = 20)`, to simulate recoveries too.
#' @param family The family of the onset-to-death delay: `lognormal()`,
#'   `Gamma(link = "log")` or `weibull()`, as in [epidist::epidist()].
#' @param recovery_family The family of the onset-to-recovery delay.
#'   `NULL`, the default, uses `family`.
#' @param max_delay Upper bound, in days, of the delays, as in
#'   [as_epidist_cure_model()]: one value for both, or a vector named by
#'   delay. Recorded delays run from 0 to `max_delay - 1` days.
#' @param onset_start First possible onset date.
#' @param onset_days Width of the onset window, in days. Onsets are uniform
#'   over it.
#' @return A data frame with `onset_date`, `death_date` (`NA` for non-fatal
#'   cases) and, with a recovery delay, `recovery_date` (`NA` for fatal
#'   cases).
#' @family simulate
#' @examples
#' simulate_linelist(n = 5, cfr = 0.6, mean = 12.75, sd = 7)
#'
#' # with recoveries, timed by a gamma delay
#' simulate_linelist(
#'   n = 5, cfr = 0.6,
#'   mean = c(death = 12.75, recovery = 20), sd = c(death = 7, recovery = 8),
#'   recovery_family = Gamma(link = "log")
#' )
#' @export
simulate_linelist <- function(n = 200, cfr = 0.5, mean, sd,
                              family = brms::lognormal(),
                              recovery_family = NULL, max_delay = Inf,
                              onset_start = as.Date("2026-01-01"),
                              onset_days = 60) {
  checkmate::assert_count(n, positive = TRUE)
  checkmate::assert_number(cfr, lower = 0, upper = 1)
  if (missing(mean) || missing(sd)) {
    cli::cli_abort("Supply the {.arg mean} and {.arg sd} of the delays.")
  }
  mean <- .delay_moment(mean, "mean")
  sd <- .delay_moment(sd, "sd")
  if (!setequal(names(mean), names(sd))) {
    cli::cli_abort("{.arg mean} and {.arg sd} must name the same delays.")
  }
  families <- list(
    death = .simulate_family(family),
    recovery = .simulate_family(recovery_family %||% family)
  )
  max_delay <- .max_delays(max_delay)

  onset <- as.Date(onset_start) + sample.int(onset_days, n, replace = TRUE) - 1
  fatal <- stats::runif(n) < cfr
  draw <- function(delay) {
    return(.simulate_delay(n, families[[delay]], mean[[delay]], sd[[delay]],
      max_delay = max_delay[[delay]]
    ))
  }
  otd <- draw("death")
  death_date <- as.Date(rep(NA, n))
  death_date[fatal] <- onset[fatal] + otd[fatal]
  out <- data.frame(onset_date = onset, death_date = death_date)

  if ("recovery" %in% names(mean)) {
    otr <- draw("recovery")
    recovery_date <- as.Date(rep(NA, n))
    recovery_date[!fatal] <- onset[!fatal] + otr[!fatal]
    out$recovery_date <- recovery_date
  }
  return(out)
}

# A delay mean or sd: one unnamed value for the death delay, or values named
# by delay.
.delay_moment <- function(x, arg) {
  checkmate::assert_numeric(x,
    lower = .Machine$double.eps, any.missing = FALSE,
    min.len = 1, max.len = 2, .var.name = arg
  )
  if (is.null(names(x))) {
    checkmate::assert_number(x, .var.name = arg)
    names(x) <- "death"
  }
  checkmate::assert_names(names(x),
    subset.of = c("death", "recovery"),
    must.include = "death", .var.name = arg
  )
  return(x)
}

# The name of a delay family simulate_linelist() supports.
.simulate_family <- function(family) {
  name <- epidist::epidist_family_dist(family)$name
  if (!name %in% c("lognormal", "gamma", "weibull")) {
    cli::cli_abort(
      "{.fn simulate_linelist} supports lognormal, gamma and Weibull delays."
    )
  }
  return(name)
}

# A delay family's brms parameters from its mean and standard deviation.
.from_moments <- function(family, mean, sd) {
  return(switch(family,
    lognormal = {
      log_sd <- sqrt(log(1 + (sd / mean)^2))
      list(mu = log(mean) - log_sd^2 / 2, sigma = log_sd)
    },
    gamma = list(mu = mean, shape = (mean / sd)^2),
    weibull = {
      cv <- sd / mean
      shape <- stats::uniroot(function(k) {
        return(sqrt(gamma(1 + 2 / k) / gamma(1 + 1 / k)^2 - 1) - cv)
      }, c(0.1, 50))$root
      list(mu = mean, shape = shape)
    }
  ))
}

# Recorded delays, in whole days, from a family's mean and sd: a doubly
# interval-censored draw with the onset uniform within its day, truncated at
# `max_delay`.
.simulate_delay <- function(n, family, mean, sd, max_delay = Inf) {
  delay_dist <- epidist::epidist_family_dist(family)
  native <- delay_dist$args(.from_moments(family, mean, sd))
  if (do.call(delay_dist$p, c(list(max_delay), native)) <= 0) {
    cli::cli_abort(paste0(
      "The delay's {.arg max_delay} ({max_delay} days) leaves it no ",
      "probability. Raise it, or widen the delay."
    ))
  }
  return(do.call(primarycensored::rpcens, c(
    list(n = n, rdist = delay_dist$r, pwindow = 1, swindow = 1, D = max_delay),
    native
  )))
}
