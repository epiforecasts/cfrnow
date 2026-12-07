# The Stan likelihood against an R reference built from primarycensored's R
# functions, case by case.

cure_functions <- function(template, holes) {
  code <- paste(
    "functions {",
    .pcd_stan_functions(),
    .fill_stan_template(template, holes),
    "}",
    sep = "\n"
  )
  model <- cmdstanr::cmdstan_model(
    cmdstanr::write_stan_file(code),
    compile_standalone = TRUE, quiet = TRUE
  )
  return(model$functions)
}

lognormal_holes <- function() {
  holes <- list(
    family = "lognormal",
    death_pars = "real mu, real sigma",
    death_id = primarycensored::pcd_stan_dist_id("lognormal", "delay"),
    death_reparam = "mu, sigma",
    primary = epidist::epidist_primary_stancode("uniform"),
    primary_pars = "",
    death_upper = "positive_infinity()"
  )
  return(holes)
}

ref_pmf <- function(y, pwindow, swindow, meanlog, sdlog) {
  pmf <- primarycensored::dprimarycensored(
    y, stats::plnorm,
    pwindow = pwindow, swindow = swindow, D = Inf,
    meanlog = meanlog, sdlog = sdlog
  )
  return(pmf)
}

ref_cdf <- function(y, pwindow, meanlog, sdlog) {
  cdf <- primarycensored::pprimarycensored(
    y, stats::plnorm,
    pwindow = pwindow, D = Inf, meanlog = meanlog, sdlog = sdlog
  )
  return(cdf)
}

test_that("the death-only lpmf matches an R reference", {
  skip_if_no_cmdstan()
  fns <- cure_functions(
    "cure_lpmf_death.stan",
    c(lognormal_holes(), .loss_holes(NULL, character(), FALSE))
  )
  mu <- 2.2
  sigma <- 0.6
  prob <- 0.3
  cases <- expand.grid(y = c(1, 4, 9, 25), pwindow = c(1, 3))
  for (i in seq_len(nrow(cases))) {
    y <- cases$y[i]
    pw <- cases$pwindow[i]
    lpmf <- function(outcome) {
      return(fns$cfrnow_lognormal_lpmf(
        y, mu, sigma, prob, outcome, pw, 1, numeric(0)
      ))
    }
    expect_equal(
      lpmf(1),
      log(prob) + log(ref_pmf(y, pw, 1, mu, sigma)),
      tolerance = 1e-10
    )
    expect_equal(lpmf(3), log1p(-prob), tolerance = 1e-10)
    expect_equal(
      lpmf(0),
      log1p(-prob * ref_cdf(y, pw, mu, sigma)),
      tolerance = 1e-10
    )
  }
})

test_that("the two-outcome lpmf with loss matches an R reference", {
  skip_if_no_cmdstan()
  rid <- primarycensored::pcd_stan_dist_id("lognormal", "delay")
  holes <- c(
    lognormal_holes(),
    .loss_holes(.loss_parts("shared"), "loss", TRUE),
    list(
      recovery_pars = "real rmu, real rsigma", recovery_id = rid,
      recovery_reparam = "rmu, rsigma",
      recovery_upper = "positive_infinity()"
    )
  )
  fns <- cure_functions("cure_lpmf_two_outcome.stan", holes)
  mu <- 2.2
  sigma <- 0.6
  rmu <- 2.8
  rsigma <- 0.4
  prob <- 0.3
  loss <- 0.15
  for (y in c(1, 6, 14, 40)) {
    lpmf <- function(outcome) {
      return(fns$cfrnow_lognormal_lpmf(
        y, mu, sigma, prob, rmu, rsigma, loss, outcome, 1, 1, numeric(0)
      ))
    }
    kept <- log1p(-loss)
    expect_equal(
      lpmf(1),
      kept + log(prob) + log(ref_pmf(y, 1, 1, mu, sigma)),
      tolerance = 1e-10
    )
    expect_equal(
      lpmf(2),
      kept + log1p(-prob) + log(ref_pmf(y, 1, 1, rmu, rsigma)),
      tolerance = 1e-10
    )
    expect_equal(lpmf(3), kept + log1p(-prob), tolerance = 1e-10)
    unresolved <- loss + (1 - loss) * (
      prob * (1 - ref_cdf(y, 1, mu, sigma)) +
        (1 - prob) * (1 - ref_cdf(y, 1, rmu, rsigma))
    )
    expect_equal(lpmf(0), log(unresolved), tolerance = 1e-10)
  }
})
