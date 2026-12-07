# Coverage without a sampler: drive model generation through make_stancode,
# which exercises the family, formula, prior and stancode methods but needs no
# CmdStan, so it runs on CI where the fit tests skip.

stancode_for <- function(cure, family = brms::lognormal(), formula = mu ~ 1,
                         ...) {
  code <- epidist::epidist(cure,
    formula = formula, family = family, fn = brms::make_stancode, ...
  )
  return(code)
}

# primarycensored's own functions are in the code too, so look only at the
# cure lpmf cfrnow generates
cure_lpmf <- function(code) {
  lpmf <- regmatches(code, regexpr(
    "(?s)real cfrnow_lognormal_lpmf.*?\n}", code,
    perl = TRUE
  ))
  return(lpmf)
}

lognormal_cure <- function(n = 100, obs_time = NULL, ...) {
  cure <- as_epidist_cure_model(
    simulate_linelist(n = n, cfr = 0.4, mean = 12.49, sd = 6.66),
    obs_time = obs_time, ...
  )
  return(cure)
}

test_that("a death-only lognormal fit generates the cure lpmf", {
  code <- stancode_for(lognormal_cure())
  expect_true(grepl("cfrnow_lognormal_lpmf", code, fixed = TRUE))
  expect_true(grepl("primarycensored", code, fixed = TRUE))
  # the death-only template floors its unresolved-case survival on the log
  # scale too, not just the two-outcome one
  expect_true(grepl("log1m_exp", code, fixed = TRUE))
  expect_true(grepl("primarycensored_lcdf", code, fixed = TRUE))
})

test_that("a gamma fit generates a gamma cure lpmf", {
  cure <- as_epidist_cure_model(
    simulate_linelist(
      n = 100,
      cfr = 0.4,
      mean = 8,
      sd = 4,
      family = stats::Gamma(link = "log")
    )
  )
  code <- stancode_for(cure, stats::Gamma(link = "log"))
  expect_true(grepl("cfrnow_gamma_lpmf", code, fixed = TRUE))
  expect_error(
    stancode_for(cure, stats::Gamma()), "log link"
  )
})

test_that("a two-outcome fit generates recovery branches with its own family", {
  ll <- simulate_linelist(
    n = 200,
    cfr = 0.4,
    mean = c(death = 12, recovery = 20),
    sd = c(death = 6, recovery = 8),
    family = stats::Gamma(link = "log"),
    recovery_family = brms::lognormal()
  )
  cure <- as_epidist_cure_model(ll, recovery_family = brms::lognormal())
  expect_true(attr(cure, "use_recovery"))
  code <- stancode_for(cure, stats::Gamma(link = "log"))
  # timed-recovery branch present
  expect_true(grepl("outcome == 2", code, fixed = TRUE))
  # recovery params are r-prefixed
  expect_true(grepl("rmu", code, fixed = TRUE))
  # with the lognormal's own dpars
  expect_true(grepl("rsigma", code, fixed = TRUE))
})

test_that("the recovery delay defaults to the death delay's family", {
  ll <- simulate_linelist(
    n = 100,
    cfr = 0.4,
    mean = c(death = 12.49, recovery = 20),
    sd = c(death = 6.66, recovery = 8)
  )
  cure <- as_epidist_cure_model(ll, obs_time = NULL)
  code <- stancode_for(cure)
  expect_true(grepl("real rmu, real rsigma", code, fixed = TRUE))
})

test_that("cfrnow sets default priors through epidist_model_prior()", {
  cure <- lognormal_cure()
  prior <- epidist::epidist_model_prior(cure, brms::bf(mu ~ 1))
  expect_identical(prior$dpar, "prob")
  expect_identical(prior$class, "Intercept")
  # close to uniform on the probability scale
  expect_equal(.prob_prior_sd(prior), 1 / sqrt(12), tolerance = 0.03)

  # an intercept-free prob formula gets the prior on its coefficients
  expect_true(.prob_has_intercept(mu ~ 1))
  expect_true(.prob_has_intercept(brms::bf(mu ~ 1, prob ~ grp)))
  expect_false(.prob_has_intercept(brms::bf(mu ~ 1, prob ~ 0 + grp)))
  prior_b <- epidist::epidist_model_prior(
    cure, brms::bf(mu ~ 1, prob ~ 0 + grp)
  )
  expect_identical(prior_b$class, "b")
})

test_that("the recovery delay takes its family's epidist priors", {
  ll <- simulate_linelist(
    n = 100,
    cfr = 0.4,
    mean = c(death = 12.49, recovery = 20),
    sd = c(death = 6.66, recovery = 8)
  )
  cure <- as_epidist_cure_model(ll, recovery_family = brms::lognormal())
  prior <- epidist::epidist_model_prior(cure, brms::bf(mu ~ 1))
  expect_setequal(prior$dpar, c("prob", "rmu", "rsigma"))
  family_prior <- epidist::epidist_family_prior(
    structure(brms::lognormal(), class = c("lognormal", "brmsfamily")),
    mu ~ 1
  )
  expect_identical(
    prior$prior[prior$dpar == "rsigma"],
    family_prior$prior[family_prior$dpar == "sigma"]
  )
})

test_that("an intercept-free prob formula generates cleanly", {
  a <- simulate_linelist(n = 80, cfr = 0.3, mean = 12.49, sd = 6.66)
  b <- simulate_linelist(n = 80, cfr = 0.6, mean = 12.49, sd = 6.66)
  ca <- as_epidist_cure_model(a, obs_time = NULL)
  cb <- as_epidist_cure_model(b, obs_time = NULL)
  ca$grp <- "x"
  cb$grp <- "y"
  cure <- as_epidist_cure_model(rbind(ca, cb))
  code <- stancode_for(cure, formula = brms::bf(mu ~ 1, prob ~ 0 + grp))
  expect_true(grepl("b_prob", code, fixed = TRUE))
})

test_that("user priors replace the defaults, including fixed delays", {
  code <- stancode_for(
    lognormal_cure(),
    prior = brms::prior(constant(2.4), class = "Intercept") +
      brms::prior(constant(-0.7), class = "Intercept", dpar = "sigma") +
      brms::prior(normal(-1, 0.5), class = "Intercept", dpar = "prob")
  )
  expect_true(grepl("Intercept = 2.4", code, fixed = TRUE))
  expect_true(grepl("normal_lpdf(Intercept_prob | -1, 0.5)", code,
    fixed = TRUE
  ))
})

test_that("survival terms are computed on the log scale", {
  cure <- as_epidist_cure_model(
    simulate_linelist(
      n = 200,
      cfr = 0.4,
      mean = c(death = 6, recovery = 12),
      sd = c(death = 5, recovery = 4),
      family = stats::Gamma(link = "log")
    ),
    obs_time = as.Date("2026-02-01")
  )
  code <- stancode_for(cure, stats::Gamma(link = "log"))
  # a long follow-up rounds the cdf to 1, where log1m() rejects the draw
  expect_true(grepl("log1m_exp", code, fixed = TRUE))
  expect_true(grepl("primarycensored_lcdf", code, fixed = TRUE))
  expect_false(grepl("log1m(fbar", code, fixed = TRUE))
})

test_that("the survival floor is a ternary, which passes NaN on", {
  ll <- simulate_linelist(
    n = 100,
    cfr = 0.4,
    mean = c(death = 12.49, recovery = 20),
    sd = c(death = 6.66, recovery = 8)
  )
  two <- as_epidist_cure_model(ll, obs_time = NULL)
  for (code in list(stancode_for(lognormal_cure()), stancode_for(two))) {
    code <- cure_lpmf(code)
    # fmin() returns the other argument when one is NaN, hiding it
    expect_false(grepl("fmin(", code, fixed = TRUE))
    expect_true(grepl("> -1e-12 ? -1e-12 :", code, fixed = TRUE))
  }
})

test_that("the generated model is valid Stan with reduce_sum threading", {
  skip_if_no_cmdstan()
  ll <- simulate_linelist(
    n = 100,
    cfr = 0.4,
    mean = c(death = 12.49, recovery = 20),
    sd = c(death = 6.66, recovery = 8)
  )
  for (cure in list(
    lognormal_cure(),
    as_epidist_cure_model(
      ll,
      obs_time = max(ll$onset_date) - 5, loss = "shared"
    )
  )) {
    code <- stancode_for(
      cure,
      threads = brms::threading(2), backend = "cmdstanr"
    )
    expect_true(grepl("reduce_sum", code, fixed = TRUE))
    model <- cmdstanr::cmdstan_model(
      cmdstanr::write_stan_file(code),
      compile = FALSE
    )
    expect_true(suppressMessages(model$check_syntax(quiet = TRUE)))
  }
})

test_that("a delay max truncates the generated lpmf", {
  unbounded <- cure_lpmf(stancode_for(lognormal_cure()))
  expect_true(grepl("positive_infinity()", unbounded, fixed = TRUE))

  bounded <- cure_lpmf(stancode_for(lognormal_cure(max_delay = c(death = 80))))
  # recorded delays run from 0 to max - 1
  expect_true(grepl("80.00000000", bounded, fixed = TRUE))
  expect_false(grepl("positive_infinity()", bounded, fixed = TRUE))
})

test_that("a delay max is a positive whole number of days", {
  expect_identical(.delay_max(Inf), Inf)
  expect_identical(.delay_max(30), 30)
  expect_identical(.delay_max(34.5), 35)
  expect_error(.delay_max(0), "not >=")
})

test_that("loss adds loss parameters and the mixture to the lpmf", {
  ll <- simulate_linelist(
    n = 100,
    cfr = 0.4,
    mean = c(death = 6, recovery = 12),
    sd = c(death = 4, recovery = 4),
    family = stats::Gamma(link = "log")
  )
  d <- as_epidist_cure_model(ll, obs_time = max(ll$onset_date) - 5)
  code_for <- function(loss) {
    code <- stancode_for(
      as_epidist_cure_model(d, loss = loss), stats::Gamma(link = "log")
    )
    return(code)
  }

  plain <- code_for("none")
  expect_false(grepl("real loss", plain, fixed = TRUE))

  # one probability whatever the outcome
  shared <- code_for("shared")
  expect_true(grepl("real loss,", shared, fixed = TRUE))
  expect_true(grepl("log1m(loss) + log(prob)", shared, fixed = TRUE))
  expect_true(grepl("log(prob) + log(loss)", shared, fixed = TRUE))
  expect_true(grepl("log1m(prob) + log(loss)", shared, fixed = TRUE))
  expect_true(grepl("Intercept_loss | 0, 1.7", shared, fixed = TRUE))

  # every death recorded, a recovery sometimes not: no loss term for deaths
  one_sided <- code_for("recovery")
  expect_false(grepl("dloss", one_sided, fixed = TRUE))
  expect_true(grepl("log1m(rloss) + log1m(prob)", one_sided, fixed = TRUE))
  expect_true(grepl("log(prob) + log_surv_d", one_sided, fixed = TRUE))
  expect_false(grepl("log(prob) + log(", one_sided, fixed = TRUE))

  # both halves: two parameters, and a warning that the data cannot split them
  expect_warning(code_for("both"), "cannot tell apart")
  both <- suppressWarnings(code_for("both"))
  expect_true(grepl("real dloss, real rloss", both, fixed = TRUE))
})

test_that("the primarycensored Stan functions need no C++ header", {
  code <- .pcd_stan_functions()
  # a function declared without a body needs a C++ definition from a header
  declared <- "(?m)^\\s*real\\s+primarycensored_\\w+\\([^;{]*\\)\\s*;"
  expect_false(grepl(declared, code, perl = TRUE))
  expect_match(code, "primarycensored_lpmf", fixed = TRUE)
  expect_match(code, "primarycensored_lcdf", fixed = TRUE)
})

test_that("identical cases are aggregated into weighted patterns", {
  cure <- lognormal_cure(n = 300, obs_time = as.Date("2026-02-01"))
  cure$grp <- rep_len(c("a", "b"), nrow(cure))
  transform <- function(formula) {
    fam <- epidist::epidist_family(cure, brms::lognormal())
    formula <- epidist::epidist_formula(cure, fam, formula)
    return(epidist::epidist_transform_data_model(cure, fam, formula))
  }
  agg <- transform(brms::bf(mu ~ 1, prob ~ grp))
  expect_lt(nrow(agg), nrow(cure))
  expect_identical(sum(agg$n), nrow(cure))
  for (a in c("use_recovery", "delay_max", "loss_parts", "loss_dpars")) {
    expect_identical(attr(agg, a), attr(cure, a))
  }
  key <- c("y", "outcome", "pwindow", "swindow", "grp")
  expect_false(anyDuplicated(agg[key]) > 0)
  # each pattern counts the cases that share it
  counts <- stats::aggregate(
    rep(1, nrow(cure)), as.data.frame(cure)[key], sum
  )
  merged <- merge(agg, counts, by = key)
  expect_identical(as.numeric(merged$n), as.numeric(merged$x))
  # a covariate the formula does not use does not split patterns
  plain <- transform(brms::bf(mu ~ 1))
  expect_lt(nrow(plain), nrow(agg))
  expect_true(grepl("weights", stancode_for(cure), fixed = TRUE))
})

test_that("the cure family tells epidist its delay family", {
  cure <- lognormal_cure()
  families <- list(
    lognormal = brms::lognormal(),
    gamma = stats::Gamma(link = "log"),
    weibull = brms::weibull()
  )
  for (name in names(families)) {
    family <- epidist::epidist_family(cure, family = families[[name]])
    expect_s3_class(family, "cfrnow_family")
    delay <- epidist::epidist_delay_family(family)
    expect_identical(delay$name, name)
    expect_identical(delay$dpars, brms::brmsfamily(name)$dpars)
  }
})

test_that("an unsupported recovery family is rejected without recoveries", {
  expect_error(
    lognormal_cure(recovery_family = brms::exponential()),
    "supports"
  )
})

test_that("the family epidist passes to the stancode carries cfrnow's meta", {
  cure <- lognormal_cure()
  family <- epidist::epidist_family(cure, brms::lognormal())
  expect_identical(family$cfrnow$family, "lognormal")
  expect_false(family$cfrnow$use_recovery)
})

test_that("the cure lpmf has the expected structure for each model", {
  set.seed(11)
  ll <- simulate_linelist(
    n = 300,
    cfr = 0.4,
    mean = c(death = 6, recovery = 12),
    sd = c(death = 4, recovery = 4),
    family = stats::Gamma(link = "log")
  )
  d <- as_epidist_cure_model(ll, obs_time = max(ll$onset_date) - 5)
  has <- function(code, lines) {
    for (line in lines) expect_true(grepl(line, code, fixed = TRUE), line)
    return(invisible(code))
  }
  lacks <- function(code, lines) {
    for (line in lines) expect_false(grepl(line, code, fixed = TRUE), line)
    return(invisible(code))
  }

  death_only <- stancode_for(lognormal_cure())
  has(death_only, c(
    "real cfrnow_lognormal_lpmf(data int y, real mu, real sigma, real prob,",
    "data real outcome, data real pwindow,",
    "y | 1, {mu, sigma}, pwindow, y + swindow, 0.0,",
    "cfrnow_lognormal_lpmf(Y[n] | mu[n], sigma[n], prob[n], vreal1[n]"
  ))
  lacks(death_only, c("outcome == 2", "rmu", "loss"))

  two <- stancode_for(
    as_epidist_cure_model(d,
      recovery_family = brms::lognormal(),
      max_delay = c(death = 60, recovery = 90)
    ),
    stats::Gamma(link = "log")
  )
  has(two, c(
    "real cfrnow_gamma_lpmf(data int y, real mu, real shape, real prob,",
    "real rmu, real rsigma, data real outcome,",
    "y | 2, {shape, shape ./ mu}, pwindow, y + swindow, 0.0,",
    "y | 1, {rmu, rsigma}, pwindow, y + swindow, 0.0,",
    "60.00000000, 1, primary_params);",
    "90.00000000, 1, primary_params);",
    "prob[n], rmu[n], rsigma[n], vreal1[n]"
  ))
  lacks(two, "loss")

  both_cure <- function() {
    return(as_epidist_cure_model(d,
      loss = "both", recovery_family = brms::lognormal()
    ))
  }
  expect_warning(both_cure(), "cannot tell apart")
  both <- stancode_for(
    suppressWarnings(both_cure()), stats::Gamma(link = "log")
  )
  has(both, c(
    "real rmu, real rsigma, real dloss, real rloss, data real outcome,",
    "return log1m(dloss) + log(prob) + primarycensored_lpmf(",
    "return log1m(rloss) + log1m(prob) + primarycensored_lpmf(",
    "return log_sum_exp({log(prob) + log(dloss),",
    "prob[n], rmu[n], rsigma[n], dloss[n], rloss[n], vreal1[n]"
  ))
})

test_that("an exponential growth primary adds pgrowth to the cure lpmf", {
  uniform <- cure_lpmf(stancode_for(lognormal_cure()))
  expect_match(uniform, "1, primary_params", fixed = TRUE)
  grow <- cure_lpmf(stancode_for(lognormal_cure(primary = "expgrowth")))
  expect_match(grow, "real pgrowth", fixed = TRUE)
  expect_match(grow, "2, {pgrowth}", fixed = TRUE)
  expect_false(grepl("1, primary_params", grow, fixed = TRUE))
})
