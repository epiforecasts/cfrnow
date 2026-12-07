test_that("retrospective fit resolves every non-death and counts every death", {
  ll <- data.frame(
    onset_date = as.Date("2026-01-01") + c(0, 1, 2, 3),
    death_date = as.Date(c("2026-01-10", NA, "2026-01-15", NA))
  )
  d <- as_epidist_cure_model(ll, obs_time = NULL)
  expect_identical(n_outcome(d, 1), 2L)
  expect_identical(n_outcome(d, 3), 2L) # both survivors treated as resolved
  expect_identical(n_outcome(d, 0), 0L) # nothing right-censored retrospectively
  expect_identical(nrow(d), 4L)
})

test_that("real-time cut-off censors survivors and hides later deaths", {
  ll <- data.frame(
    onset_date = as.Date("2026-01-01") + c(0, 1, 2),
    # death 1 known by cut-off; death 2 happens after the cut-off; case 3 alive
    death_date = as.Date(c("2026-01-05", "2026-01-20", NA))
  )
  d <- as_epidist_cure_model(ll, obs_time = as.Date("2026-01-10"))
  expect_identical(n_outcome(d, 1), 1L) # only the death dated on/before cut-off
  # the future death and the still-alive case
  expect_identical(n_outcome(d, 0), 2L)
  expect_identical(n_outcome(d, 3), 0L)
  expect_true(all(d$y[d$outcome == 0] >= 0))
})

test_that("impossible onset->death delays are dropped with a warning", {
  ll <- data.frame(
    onset_date = as.Date(c("2026-01-10", "2026-01-01")),
    # first: death before onset
    death_date = as.Date(c("2026-01-05", "2026-01-08"))
  )
  expect_warning(as_epidist_cure_model(ll, obs_time = NULL), "unusable")
  d <- suppressWarnings(as_epidist_cure_model(ll, obs_time = NULL))
  expect_identical(n_outcome(d, 1), 1L)
  expect_identical(nrow(d), 1L) # the bad record is dropped entirely
})

test_that("missing onset dates are dropped with a warning, not silently kept", {
  ll <- data.frame(
    onset_date = as.Date(c("2026-01-01", NA, "2026-01-03")),
    death_date = as.Date(c("2026-01-10", "2026-01-08", NA))
  )
  expect_warning(as_epidist_cure_model(ll, obs_time = NULL), "unusable")
  d <- suppressWarnings(as_epidist_cure_model(ll, obs_time = NULL))
  expect_identical(nrow(d), 2L) # the NA-onset row is dropped
  expect_identical(n_outcome(d, 1), 1L) # not counted as a phantom death
  expect_false(anyNA(d$y[d$outcome == 1]))
  expect_false(is.na(nrow(d)))
  expect_false(is.na(n_outcome(d, 3)))
})

test_that("inverted onset windows are dropped, not given negative widths", {
  ll <- data.frame(
    onset_date = as.Date("2026-01-05"),
    onset_lower = as.Date("2026-01-05"),
    onset_upper = as.Date("2026-01-01"), # upper before lower
    death_date = as.Date("2026-01-10")
  )
  expect_error(
    expect_warning(as_epidist_cure_model(ll, obs_time = NULL), "unusable"),
    "no usable cases"
  )
})

test_that("cases with onset after the cut-off are excluded with a message", {
  ll <- data.frame(
    # the second case's onset is after the cut-off
    onset_date = as.Date(c("2026-01-01", "2026-01-20")),
    death_date = as.Date(c("2026-01-08", NA))
  )
  expect_message(
    as_epidist_cure_model(ll, obs_time = as.Date("2026-01-10")),
    "onset after the cut-off"
  )
  d <- suppressMessages(
    as_epidist_cure_model(ll, obs_time = as.Date("2026-01-10"))
  )
  expect_identical(nrow(d), 1L)
})

test_that("retrospective obs_time field is a Date, matching real-time mode", {
  ll <- data.frame(
    onset_date = as.Date("2026-01-01"),
    death_date = as.Date("2026-01-10")
  )
  expect_s3_class(as_epidist_cure_model(ll, obs_time = NULL)$obs_time, "Date")
})

test_that("a non-NULL NA obs_time is rejected", {
  ll <- data.frame(
    onset_date = as.Date("2026-01-01"),
    death_date = as.Date("2026-01-10")
  )
  expect_error(as_epidist_cure_model(ll, obs_time = NA), "valid date")
})

test_that("onset windows widen the primary censoring width", {
  ll <- data.frame(
    onset_date = as.Date("2026-01-01"),
    onset_lower = as.Date("2026-01-01"),
    onset_upper = as.Date("2026-01-04"),
    death_date = as.Date("2026-01-12")
  )
  d <- as_epidist_cure_model(ll, obs_time = NULL)
  # the window's width plus one day
  expect_identical(d$pwindow[d$outcome == 1], 4)
})

test_that("a case with no onset window keeps a one-day window at its onset", {
  ll <- data.frame(
    onset_date = as.Date(c("2026-01-05", "2026-01-06")),
    # only the first case's onset is uncertain
    onset_lower = as.Date(c("2026-01-03", NA)),
    onset_upper = as.Date(c("2026-01-05", NA)),
    death_date = as.Date(c(NA, NA))
  )
  expect_no_warning(
    as_epidist_cure_model(ll, obs_time = as.Date("2026-01-20"))
  )
  d <- as_epidist_cure_model(ll, obs_time = as.Date("2026-01-20"))
  expect_identical(nrow(d), 2L)
  expect_identical(d$pwindow, c(3, 1))
})

test_that("an onset window reaching past the cut-off is cut back to it", {
  ll <- data.frame(
    onset_date = as.Date(c(NA, "2026-01-10")),
    onset_lower = as.Date(c("2026-01-15", "2026-01-10")),
    onset_upper = as.Date(c("2026-01-25", "2026-01-10")),
    death_date = as.Date(c(NA, NA))
  )
  d <- as_epidist_cure_model(ll, obs_time = as.Date("2026-01-20"))
  # the case was known by the 20th, so its onset lies in [15th, 20th]
  expect_identical(d$pwindow, c(6, 1))
  expect_identical(d$y[1], 6L)

  # retrospectively the whole window stays
  r <- as_epidist_cure_model(ll, obs_time = NULL)
  expect_identical(r$pwindow, c(11, 1))
})

test_that("recovered-by-cutoff cases are timed recoveries, not censored", {
  ll <- data.frame(
    onset_date = as.Date("2026-01-01") + c(0, 1, 2),
    death_date = as.Date(c("2026-01-05", NA, NA)),
    # case 2 recovered by cut-off
    recovery_date = as.Date(c(NA, "2026-01-08", NA))
  )
  d <- as_epidist_cure_model(ll, obs_time = as.Date("2026-01-10"))
  expect_identical(n_outcome(d, 1), 1L) # case 1 died
  expect_identical(n_outcome(d, 2), 1L) # case 2 recovered -> timed recovery
  # onset 2026-01-02 to recovery 2026-01-08
  expect_identical(d$y[d$outcome == 2], 6L)
  expect_identical(n_outcome(d, 0), 1L) # case 3 still unresolved -> censored
})

test_that("recovery_date absent reproduces the censor-everything behaviour", {
  ll <- data.frame(
    onset_date = as.Date("2026-01-01") + c(0, 1),
    death_date = as.Date(c(NA, NA))
  )
  d <- as_epidist_cure_model(ll, obs_time = as.Date("2026-01-10"))
  expect_identical(n_outcome(d, 3), 0L) # no recovery info -> both censored
  expect_identical(n_outcome(d, 0), 2L)
})

test_that("a recovery before onset is dropped as unusable", {
  ll <- data.frame(
    onset_date = as.Date(c("2026-01-10", "2026-01-01")),
    death_date = as.Date(c(NA, NA)),
    # case 1 recovers before its onset
    recovery_date = as.Date(c("2026-01-05", "2026-01-09"))
  )
  expect_warning(
    as_epidist_cure_model(ll, obs_time = as.Date("2026-01-15")), "unusable"
  )
  d <- suppressWarnings(
    as_epidist_cure_model(ll, obs_time = as.Date("2026-01-15"))
  )
  expect_identical(nrow(d), 1L) # bad record dropped
  expect_identical(n_outcome(d, 2), 1L) # case 2 is a valid recovery
})

test_that("onset and other line-list columns are carried through", {
  ll <- data.frame(
    onset_date = as.Date("2026-01-01") + c(0, 1, 2),
    death_date = as.Date(c("2026-01-05", NA, NA)),
    region = c("A", "B", "A"),
    stringsAsFactors = FALSE
  )
  d <- as_epidist_cure_model(ll, obs_time = as.Date("2026-01-10"))
  expect_s3_class(d, "epidist_cure_model")
  expect_identical(d$region, ll$region)
  expect_s3_class(d$onset, "Date")
  expect_identical(d$outcome, c(1, 0, 0))
  # the dates the model columns replace are not carried
  expect_false(any(c("onset_date", "death_date") %in% names(d)))
  # a line-list column with a model column's name is rejected
  ll$y <- 1
  expect_error(
    as_epidist_cure_model(ll, obs_time = as.Date("2026-01-10")),
    "columns the model uses: y"
  )
  # so is a column `n`, which the model reads as a case count
  ll$y <- NULL
  ll$n <- 5
  expect_error(
    as_epidist_cure_model(ll, obs_time = as.Date("2026-01-10")),
    "columns the model uses: n"
  )
})

test_that("a bounded delay simulates the recorded delays the model fits", {
  set.seed(9)
  # a tight bound, where the delay's bulk sits against it: drawing the onset
  # offset and the delay separately biases the top day upwards by about 2%
  # here, which a wider bound would hide inside Monte Carlo noise
  mx <- 6
  ll <- simulate_linelist(
    n = 200000,
    cfr = 1,
    mean = 12.49,
    sd = 6.66,
    max_delay = c(death = mx)
  )
  recorded <- as.numeric(ll$death_date - ll$onset_date)
  # the bound applies to the recorded delay, so it runs from 0 to max - 1
  expect_identical(max(recorded), mx - 1)

  # and each day carries the probability the likelihood gives it
  empirical <- as.numeric(table(factor(recorded, levels = 0:(mx - 1))))
  empirical <- empirical / sum(empirical)
  model <- primarycensored::dprimarycensored(
    0:(mx - 1), stats::plnorm,
    pwindow = 1, swindow = 1, D = mx, meanlog = 2.4, sdlog = 0.5
  )
  expect_lt(sum(abs(empirical - model)) / 2, 0.004)
})

test_that("last_contact_date censors a case where its follow-up stops", {
  ll <- data.frame(
    onset_date = as.Date("2026-01-01") + c(0, 0, 0, 0),
    death_date = as.Date(c("2026-01-10", NA, NA, NA)),
    recovery_date = as.Date(c(NA, "2026-01-08", NA, NA)),
    seen = as.Date(c(NA, NA, "2026-01-05", NA))
  )
  d <- as_epidist_cure_model(ll,
    obs_time = as.Date("2026-01-31"), last_contact_date = "seen"
  )
  # case 3 stops being observed on the 5th, case 4 runs to the cut-off
  expect_identical(d$outcome, c(1, 2, 0, 0))
  expect_identical(d$y[3:4], c(5L, 31L))

  # a retrospective fit resolves the untimed non-deaths but still censors a
  # case that stopped being followed
  r <- as_epidist_cure_model(ll, obs_time = NULL, last_contact_date = "seen")
  expect_identical(r$outcome, c(1, 2, 0, 3))
  expect_identical(r$y[3], 5L)
  expect_identical(n_outcome(r, 3), 1L)

  expect_error(
    as_epidist_cure_model(ll,
      obs_time = as.Date("2026-01-31"),
      last_contact_date = "nope"
    ),
    "not a column"
  )
})

test_that("a recorded outcome is followed to its date, not the last contact", {
  ll <- data.frame(
    onset_date = rep(as.Date("2026-01-01"), 3),
    death_date = as.Date(c("2026-01-10", NA, NA)),
    recovery_date = as.Date(c(NA, "2026-01-08", NA)),
    # a "last seen" column carrying each case's own last record, as a real
    # line list usually does
    seen = as.Date(c("2026-01-10", "2026-01-08", "2026-01-05"))
  )
  d <- as_epidist_cure_model(ll,
    obs_time = as.Date("2026-01-31"), last_contact_date = "seen"
  )
  expect_identical(d$outcome, c(1, 2, 0))
  # the death and the recovery keep the full horizon, so a replicate can draw
  # a longer delay than the one observed; only the unresolved case is cut short
  expect_identical(d$follow_up, c(31, 31, 5))
  expect_identical(d$y, c(9L, 7L, 5L))
})

test_that("obs_time can vary by case", {
  ll <- data.frame(
    onset_date = rep(as.Date("2026-01-01"), 4),
    death_date = as.Date(c("2026-01-10", "2026-01-10", NA, NA)),
    site = c("a", "b", "a", "b"),
    cutoff = as.Date(
      c("2026-01-31", "2026-01-05", "2026-01-31", "2026-01-05")
    ),
    stringsAsFactors = FALSE
  )
  # site b's data only reaches the analyst on the 5th, so its death is not yet
  # known and its survivor is censored earlier
  d <- as_epidist_cure_model(ll, obs_time = "cutoff")
  expect_identical(d$outcome, c(1, 0, 0, 0))
  expect_identical(d$y, c(9L, 5L, 31L, 5L))
  expect_identical(d$obs_time, ll$cutoff)

  # the same dates passed as a vector, and a single date for everyone
  by_vector <- as_epidist_cure_model(ll, obs_time = ll$cutoff)
  for (col in names(d)) expect_identical(by_vector[[col]], d[[col]])
  one <- as_epidist_cure_model(ll, obs_time = as.Date("2026-01-31"))
  expect_identical(one$outcome, c(1, 1, 0, 0))

  expect_error(
    as_epidist_cure_model(ll, obs_time = ll$cutoff[1:3]),
    "one date, one per row"
  )
  expect_error(
    as_epidist_cure_model(ll, obs_time = as.Date(NA)), "must be a valid date"
  )
})

test_that("a case whose onset follows its own cut-off is excluded", {
  ll <- data.frame(
    onset_date = as.Date(c("2026-01-01", "2026-01-20")),
    death_date = as.Date(c(NA, NA)),
    cutoff = as.Date(c("2026-01-31", "2026-01-10"))
  )
  expect_message(
    as_epidist_cure_model(ll, obs_time = "cutoff"),
    "1 case(s) with onset after the cut-off excluded",
    fixed = TRUE
  )
  d <- suppressMessages(as_epidist_cure_model(ll, obs_time = "cutoff"))
  expect_identical(nrow(d), 1L)
})

test_that("the returned cut-off and follow-up line up with the kept cases", {
  ll <- data.frame(
    onset_date = as.Date(c("2026-01-01", NA, "2026-01-02")),
    death_date = as.Date(c(NA, NA, NA)),
    cutoff = as.Date(c("2026-01-31", "2026-01-10", "2026-01-20"))
  )
  d <- suppressWarnings(as_epidist_cure_model(ll, obs_time = "cutoff"))
  # the middle row is unusable, so the cut-offs must skip it too
  expect_identical(nrow(d), 2L)
  expect_identical(d$obs_time, as.Date(c("2026-01-31", "2026-01-20")))
  expect_identical(d$obs_time, d$obs_time)

  # a single cut-off for the whole line list comes back once per kept case too
  one <- suppressWarnings(
    as_epidist_cure_model(ll, obs_time = as.Date("2026-01-31"))
  )
  expect_identical(one$obs_time, rep(as.Date("2026-01-31"), 2))
})

test_that("follow-up is measured from the onset window, not the onset date", {
  ll <- data.frame(
    onset_date = as.Date(c("2026-01-01", NA)),
    onset_lower = as.Date(c("2026-01-01", "2026-01-03")),
    onset_upper = as.Date(c("2026-01-01", "2026-01-05")),
    death_date = as.Date(c(NA, NA))
  )
  d <- as_epidist_cure_model(ll, obs_time = as.Date("2026-01-20"))
  # a case kept on its window alone still has a follow-up the checks can use
  expect_false(anyNA(d$follow_up))
  expect_identical(d$follow_up, c(20, 18))
  expect_identical(d$follow_up, as.numeric(d$y))
})

test_that("a per-case obs_time vector censors each case at its own cut-off", {
  ll <- data.frame(
    onset_date = as.Date("2026-01-01") + c(0, 1, 5),
    # case 1 dies; cases 2 and 3 are still unresolved at their own cut-off
    death_date = as.Date(c("2026-01-03", NA, NA))
  )
  cutoffs <- as.Date(c("2026-01-10", "2026-01-10", "2026-01-30"))
  d <- as_epidist_cure_model(ll, obs_time = cutoffs)
  expect_identical(n_outcome(d, 1), 1L)
  expect_identical(n_outcome(d, 0), 2L)
  expect_length(d$y[d$outcome == 0], 2L)
  # case 2: onset 01-02, own cut-off 01-10 -> 9-day follow-up
  # case 3: onset 01-06, own cut-off 01-30 -> 25-day follow-up
  expect_identical(d$y[d$outcome == 0], c(9L, 25L))
})

test_that("a case is excluded, or its death hidden, against its own cut-off", {
  ll <- data.frame(
    onset_date = as.Date(c("2026-01-01", "2026-01-01", "2026-01-25")),
    # case 1's site cut-off is early: its death is not yet known there
    death_date = as.Date(c("2026-01-20", NA, NA))
  )
  cutoffs <- as.Date(c("2026-01-10", "2026-01-10", "2026-01-10"))
  d <- as_epidist_cure_model(ll, obs_time = cutoffs)
  # case 1's death is after its own cut-off
  expect_identical(n_outcome(d, 1), 0L)
  # case 1 (future death) and case 2 (still alive)
  expect_identical(n_outcome(d, 0), 2L)
  # case 3's onset is after its own cut-off, so it is not yet known
  expect_identical(nrow(d), 2L)
})

test_that("obs_time accepts the name of a column of per-case cut-offs", {
  ll <- data.frame(
    onset_date = as.Date("2026-01-01") + c(0, 1, 5),
    death_date = as.Date(c("2026-01-03", NA, NA)),
    site_cutoff = as.Date(c("2026-01-10", "2026-01-10", "2026-01-30"))
  )
  d <- as_epidist_cure_model(ll, obs_time = "site_cutoff")
  expect_identical(n_outcome(d, 1), 1L)
  expect_identical(n_outcome(d, 0), 2L)
  expect_identical(d$y[d$outcome == 0], c(9L, 25L))
})

test_that("obs_time is carried through to the cases frame, per case", {
  ll <- data.frame(
    onset_date = as.Date("2026-01-01") + c(0, 1),
    death_date = as.Date(c(NA, NA))
  )
  cutoffs <- as.Date(c("2026-01-10", "2026-01-30"))
  d <- as_epidist_cure_model(ll, obs_time = cutoffs)
  expect_identical(d$obs_time, cutoffs)
})

test_that("an obs_time vector of the wrong length is rejected", {
  ll <- data.frame(
    onset_date = as.Date("2026-01-01") + c(0, 1, 2),
    death_date = as.Date(c(NA, NA, NA))
  )
  expect_error(
    as_epidist_cure_model(
      ll,
      obs_time = as.Date(c("2026-01-10", "2026-01-30"))
    ),
    "one date, one per row"
  )
})

test_that("a missing obs_time column is named in the error", {
  ll <- data.frame(
    onset_date = as.Date("2026-01-01") + 0:1,
    death_date = as.Date(c(NA, NA)),
    cutoff = as.Date("2026-01-10")
  )
  expect_error(
    as_epidist_cure_model(ll, obs_time = "cutof"),
    "neither a date nor the name of a `linelist` column"
  )
})

test_that("new_epidist_cure_model() and is_epidist_cure_model()", {
  ll <- simulate_linelist(n = 50, cfr = 0.4, mean = 12.49, sd = 6.66)
  cure <- as_epidist_cure_model(ll, obs_time = max(ll$onset_date))
  expect_true(is_epidist_cure_model(cure))
  expect_false(is_epidist_cure_model(ll))

  rows <- data.frame(
    y = c(5L, 10L), outcome = c(1, 0), pwindow = 1,
    swindow = 1L, n = 1L
  )
  built <- new_epidist_cure_model(rows)
  expect_true(is_epidist_cure_model(built))
  expect_identical(attr(built, "delay_max"), Inf)
  expect_identical(attr(built, "primary"), "uniform")
})

test_that("max_delay takes one bound or one per delay", {
  cases <- data.frame(
    y = c(5L, 8L, 10L), outcome = c(1, 2, 0), pwindow = 1, swindow = 1L
  )
  both <- as_epidist_cure_model(cases, max_delay = 30)
  expect_identical(attr(both, "delay_max"), 30)
  expect_identical(attr(both, "recovery_max"), 30)
  death <- as_epidist_cure_model(cases, max_delay = c(death = 30))
  expect_identical(attr(death, "delay_max"), 30)
  expect_identical(attr(death, "recovery_max"), Inf)
  recovery <- as_epidist_cure_model(cases, max_delay = c(recovery = 40))
  expect_identical(attr(recovery, "delay_max"), Inf)
  expect_identical(attr(recovery, "recovery_max"), 40)
  expect_error(as_epidist_cure_model(cases, max_delay = c(onset = 30)))
  expect_error(as_epidist_cure_model(cases, max_delay = c(30, 40)))
})

test_that("epidist_newdata() builds a grid with the response columns filled", {
  ll <- simulate_linelist(n = 60, cfr = 0.4, mean = 12.49, sd = 6.66)
  ll$site <- rep_len(c("a", "b", "c"), nrow(ll))
  cure <- as_epidist_cure_model(ll)
  one <- epidist::epidist_newdata(cure)
  expect_identical(nrow(one), 1L)
  expect_true(all(c("y", "outcome", "pwindow", "swindow", "n") %in% names(one)))
  sites <- epidist::epidist_newdata(cure, site, pwindow = 2)
  expect_identical(sort(sites$site), c("a", "b", "c"))
  expect_identical(unique(sites$pwindow), 2)
  expect_identical(unique(sites$outcome), 0)
  expect_error(epidist::epidist_newdata(cure, site, pwindow = -1))
})

test_that("primary sets the primary event distribution", {
  ll <- simulate_linelist(n = 50, cfr = 0.4, mean = 12.49, sd = 6.64)
  expect_identical(attr(as_epidist_cure_model(ll), "primary"), "uniform")
  grow <- as_epidist_cure_model(ll, primary = "expgrowth")
  expect_identical(attr(grow, "primary"), "expgrowth")
  expect_error(as_epidist_cure_model(ll, primary = "normal"))
})
