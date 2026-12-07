/* Death-only mixture-cure log-likelihood for one case.

   Holes (<<name>>) are filled in by epidist_stancode():
     <<family>>         delay family name (lognormal / gamma / weibull)
     <<death_pars>>     delay parameter declarations, e.g. "real mu, real sigma"
     <<death_id>>       primarycensored delay distribution id
     <<death_reparam>>  delay parameters in primarycensored's native order
     <<death_upper>>    upper truncation of the delay (positive_infinity() when
                        the delay has no max)
     <<primary>>        primarycensored primary distribution id and parameters,
                        from epidist::epidist_primary_stancode()
     <<primary_pars>>   primary distribution parameter declarations, each
                        followed by a comma; empty for a uniform primary

   outcome: 1 = observed death, 3 = resolved non-death, else = censored. */
real cfrnow_<<family>>_lpmf(data int y, <<death_pars>>, real prob,
                            <<primary_pars>>data real outcome, data real pwindow,
                            data real swindow, array[] real primary_params) {
  if (outcome == 1) {
    return log(prob) + primarycensored_lpmf(
        y | <<death_id>>, {<<death_reparam>>}, pwindow, y + swindow, 0.0,
        <<death_upper>>, <<primary>>);
  } else if (outcome == 3) {
    return log1m(prob);
  } else {
    // On the log scale: the cdf can round to (just above) 1 for a long
    // follow-up, where log1m_exp() would reject the draw. The floor keeps
    // such a case very unlikely instead of impossible. A NaN passes through
    // unchanged.
    real log_fbar = primarycensored_lcdf(
        y | <<death_id>>, {<<death_reparam>>}, pwindow, 0.0,
        <<death_upper>>, <<primary>>);
    real log_dead = log(prob) + log_fbar;
    return log1m_exp(log_dead > -1e-12 ? -1e-12 : log_dead);
  }
}
