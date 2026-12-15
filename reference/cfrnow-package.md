# cfrnow: Real-Time Case Fatality Ratio via a Mixture-Cure Survival Model

Estimates a real-time case fatality ratio (CFR) from line-list data
using a Bayesian mixture-cure survival model, registered as an 'epidist'
model type so the CFR and the onset-to-death delay both take 'brms'
formulas. Each case is fatal with probability equal to the CFR and, when
fatal, dies at an interval-censored onset-to-death delay; cases still
alive at the observation cut-off are right-censored, which corrects the
downward bias of the naive deaths / cases ratio in real time. The delay
is co-estimated with the censored delay distributions of
'primarycensored', which adjust for interval censoring of both onset and
death (Park et al. (2024)
[doi:10.1101/2024.01.12.24301247](https://doi.org/10.1101/2024.01.12.24301247)
; Charniga et al. (2024)
[doi:10.1371/journal.pcbi.1012520](https://doi.org/10.1371/journal.pcbi.1012520)
).

## See also

Useful links:

- <https://epiforecasts.io/cfrnow/>

- <https://github.com/epiforecasts/cfrnow>

- Report bugs at <https://github.com/epiforecasts/cfrnow/issues>

## Author

**Maintainer**: Sebastian Funk <sebastian.funk@lshtm.ac.uk> \[copyright
holder\]
