# One model row per usable case of a line list, classified at its cut-off:
# an observed death (timed), a recorded recovery (timed), a resolved
# non-death (untimed, in a retrospective fit) or an unresolved case censored
# at its follow-up. Columns of the line list that these rows do not replace
# are carried through. See as_epidist_cure_model() for the rules.
.cure_cases <- function(linelist, obs_time = NULL, last_contact_date = NULL) {
  if (!"onset_date" %in% names(linelist)) {
    cli::cli_abort("`linelist` needs an `onset_date` column.")
  }
  if (!"death_date" %in% names(linelist)) {
    cli::cli_abort(
      "`linelist` needs a `death_date` column (NA for non-fatal cases)."
    )
  }

  optional_date_col <- function(col, default) {
    if (col %in% names(linelist)) {
      return(as.Date(linelist[[col]]))
    }
    return(default)
  }
  onset <- as.Date(linelist$onset_date)
  # a window given only for the cases whose onset is uncertain: the others
  # keep the one-day window at their onset date
  onset_lo <- optional_date_col("onset_lower", onset)
  onset_up <- optional_date_col("onset_upper", onset)
  onset_lo[is.na(onset_lo)] <- onset[is.na(onset_lo)]
  onset_up[is.na(onset_up)] <- onset[is.na(onset_up)]
  death <- as.Date(linelist$death_date)
  no_recovery <- as.Date(rep(NA, nrow(linelist)))
  recovery <- optional_date_col("recovery_date", no_recovery)
  last_contact <- if (is.null(last_contact_date)) {
    no_recovery
  } else {
    if (!last_contact_date %in% names(linelist)) {
      cli::cli_abort(paste0(
        "`last_contact_date` ({last_contact_date}) is not a column of ",
        "`linelist`."
      ))
    }
    as.Date(linelist[[last_contact_date]])
  }

  # NULL means a retrospective fit. Store the cut-off as a typed Date so
  # downstream code (and the fit) always sees a Date; reject a stray NA so it is
  # not mistaken for a real cut-off. One cut-off per case is allowed, for data
  # that reaches the analyst site by site.
  retrospective <- is.null(obs_time)
  obs_time_col <- if (is.character(obs_time) && length(obs_time) == 1) {
    intersect(obs_time, names(linelist))
  }
  obs_time <- .case_obs_time(obs_time, linelist)
  # days are counted from the earliest onset window
  t0 <- min(c(onset_lo, onset), na.rm = TRUE)

  # In real time a case is known by its cut-off, so its onset came no later: a
  # window reaching past the cut-off is cut back to it. One that opens after
  # the cut-off is left as it is, and the case is excluded below.
  if (!retrospective) {
    known <- !is.na(onset_lo) & !is.na(onset_up) & onset_lo <= obs_time
    onset_up[known] <- pmin(onset_up[known], obs_time[known])
  }
  onset_lo_day <- as.numeric(onset_lo - t0)
  width <- as.numeric(onset_up - onset_lo) + 1 # onset-window width, days
  # one offset per case: each case is observed up to its own cut-off
  obs_offset <- if (retrospective) {
    rep(Inf, nrow(linelist))
  } else {
    as.numeric(obs_time - t0)
  }

  death_day <- as.numeric(death - t0) # NA for non-fatal
  is_death <- !is.na(death_day) & death_day <= obs_offset
  delay <- death_day - onset_lo_day # from onset-window start
  # Recovered by the cut-off (and not a death by the cut-off) = resolved.
  recovery_day <- as.numeric(recovery - t0)
  recovered <- !is.na(recovery_day) & recovery_day <= obs_offset & !is_death

  # Unusable / erroneous records: missing onset, inverted onset window, a death
  # with an impossible onset->death delay, or a recovery before onset. Guards
  # keep `bad` free of NA.
  bad <- is.na(onset_lo_day) | is.na(width) | width < 1 |
    (is_death & !is.na(delay) & delay < 0) |
    (recovered & recovery_day < onset_lo_day)
  n_dropped <- sum(bad)
  if (n_dropped > 0) {
    cli::cli_warn(paste0(
      "{n_dropped} unusable record(s) dropped (missing onset, inverted ",
      "window, death before onset, or recovery before onset)"
    ))
  }

  # Real-time: a case whose onset window opens after the cut-off is not yet
  # known, so exclude it rather than let it inflate the case count.
  future <- !retrospective & !is.na(onset_lo_day) & onset_lo_day > obs_offset
  n_future <- sum(future & !bad)
  if (n_future > 0) {
    cli::cli_inform("{n_future} case(s) with onset after the cut-off excluded")
  }

  # Follow-up runs to the end of the cut-off day, or to the end of the last day
  # the case was known unresolved when that comes first. A case whose outcome
  # was recorded was followed until it happened, whatever a last-contact column
  # says: such a column usually carries the outcome's own date, which would
  # otherwise cut the case's follow-up back to the delay it just reported.
  last_contact_day <- as.numeric(last_contact - t0)
  follow_up_end <- obs_offset + 1
  has_contact <- !is.na(last_contact_day) & !is_death & !recovered
  follow_up_end[has_contact] <- pmin(
    follow_up_end[has_contact], last_contact_day[has_contact] + 1
  )

  keep <- !bad & !future
  is_death <- is_death & keep
  recovered <- recovered & keep
  is_surv <- keep & !is_death # every kept non-death

  # A case with a last-contact date stops being observed there, so it is
  # censored even in a retrospective fit, where the other non-deaths count as
  # resolved. In real time every unrecovered non-death is censored. A death
  # or recovery dated on the cut-off day still counts, so follow-up runs to
  # the end of that day.
  lost <- has_contact & is_surv & !recovered

  # One model row per kept case. y is the delay for deaths and recoveries, 0
  # for resolved non-deaths and the follow-up for censored cases. The
  # likelihood treats each row independently, so row order does not matter.
  n <- nrow(linelist)
  y_case <- integer(n)
  outcome_case <- integer(n)
  outcome_case[is_death] <- .CURE_DEATH
  y_case[is_death] <- as.integer(round(delay[is_death]))
  outcome_case[recovered] <- .CURE_RECOVERY
  y_case[recovered] <-
    as.integer(round((recovery_day - onset_lo_day)[recovered]))
  surv_untimed <- is_surv & !recovered
  censored_case <- if (retrospective) lost else surv_untimed
  resolved_case <- surv_untimed & !censored_case
  outcome_case[resolved_case] <- .CURE_RESOLVED
  outcome_case[censored_case] <- .CURE_CENSORED
  y_case[censored_case] <- as.integer(pmax(
    follow_up_end[censored_case] - onset_lo_day[censored_case], 0
  ))
  # Days of follow-up per kept case, from the start of its onset window to
  # whichever of the cut-off and its last contact comes first. The model reads
  # this as the censored case's `y`; posterior-predictive checks replay it for
  # every case, so a case watched for less time replicates for less time.
  cases <- data.frame(
    y = y_case[keep], outcome = outcome_case[keep],
    pwindow = width[keep], swindow = rep_len(1L, sum(keep)),
    onset = onset[keep], obs_time = obs_time[keep],
    follow_up = pmax(follow_up_end[keep] - onset_lo_day[keep], 0)
  )
  used <- c(
    "onset_date", "onset_lower", "onset_upper", "death_date",
    "recovery_date", last_contact_date, obs_time_col
  )
  # `n` is the number of cases a row stands for
  clash <- intersect(setdiff(names(linelist), used), c(names(cases), "n"))
  if (length(clash) > 0) {
    cli::cli_abort(
      "The line list has columns the model uses: {toString(clash)}."
    )
  }
  carried <- setdiff(names(linelist), used)
  return(cbind(cases, as.data.frame(linelist)[keep, carried, drop = FALSE]))
}

#' Per-case observation cut-off
#'
#' `obs_time` is a single date, one date per row of `linelist`, or the name of
#' a `linelist` column holding them; `NULL` is a retrospective fit, which has no
#' cut-off. Returns one date per row either way.
#' @param obs_time The `obs_time` argument as supplied.
#' @param linelist The line list, for a column name and its row count.
#' @return A `Date` vector with one element per row of `linelist`.
#' @noRd
.case_obs_time <- function(obs_time, linelist) {
  n <- nrow(linelist)
  if (is.null(obs_time)) {
    return(as.Date(rep(NA, n)))
  }
  is_column <- is.character(obs_time) && length(obs_time) == 1 &&
    obs_time %in% names(linelist)
  if (is_column) {
    obs_time <- linelist[[obs_time]]
  }
  obs_time <- tryCatch(as.Date(obs_time), error = function(e) {
    return(cli::cli_abort(paste0(
      "`obs_time` ({toString(obs_time)}) is neither a date nor the name of a ",
      "`linelist` column."
    )))
  })
  if (!length(obs_time) %in% c(1, n)) {
    cli::cli_abort(paste0(
      "`obs_time` must be one date, one per row of `linelist`, or the name ",
      "of a `linelist` column holding them."
    ))
  }
  if (anyNA(obs_time)) {
    cli::cli_abort(
      "`obs_time` must be a valid date, or NULL for a retrospective fit."
    )
  }
  return(rep_len(obs_time, n))
}
