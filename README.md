# R code for "Multicomponent Stress-Strength Reliability Analysis Under Hjorth's Lifetime Model"

All numerical results in the revised manuscript (Tables 1-3, Figure 1 and Section 6)
are produced by these scripts. They use base R only (tested with R 4.3.3) and need
no additional packages.

| File | Purpose |
|---|---|
| `mssr_hjorth.R` | Core functions: exact Hjorth generator (`rhjorth`), Type-II censored data (`gen_data`), log-likelihood, score and Hessian, MLE by Newton-Raphson (`mle`), R_{s,k} by Gauss-Legendre quadrature (`R_sk`), delta-method ACI (`aci_R`), parametric bootstrap (`bootp_R`), prior elicitation (`elicit_prior`), Metropolis-Hastings sampler (`mh_sampler`), Chen-Shao HPD interval (`hpd`), Gelman-Rubin PSRF (`psrf`), LINEX estimate (`linex`) |
| `run_simulation.R` | Monte Carlo study (Section 5): `Rscript run_simulation.R <id> [N]`, id = 1..24 |
| `run_all.sh` | Runs a list of configuration ids one after another (N = 2000) |
| `make_tables.R` | Builds the LaTeX rows of Tables 1 and 2 from `results/*.csv` and prints the summary figures quoted in the text |
| `figure1.R` | Figure 1 (posterior densities for one simulated data set) -> `figure1.pdf` |
| `real_data.R` | Section 6 and Table 3 (software reliability data) |
| `test_engine.R` | Checks: generator vs. Hjorth CDF (KS test), quadrature vs. `integrate()`, Newton-Raphson MLE vs. `optim()` (Nelder-Mead), real-data MLE |
| `results/config_XX.csv` | Saved simulation output for the 24 configurations |

## Reproducing the paper

```
Rscript test_engine.R
./run_all.sh 1 3 5 7 9 11 13 15 17 19 21 23 &
./run_all.sh 2 4 6 8 10 12 14 16 18 20 22 24 &    # about 45 min on 2 cores
Rscript make_tables.R
Rscript figure1.R
Rscript real_data.R
```

Configuration ids: 1-6 = (alpha, beta, lambda) = (0.75, 0.5, 1.5), (s,k) = (1,3), m = 10..60;
7-12 = same parameters, (2,5); 13-18 = (1.5, 0.75, 2), (1,3); 19-24 = (1.5, 0.75, 2), (2,5).

## Settings (Section 5)

* N = 2000 replications per configuration.
* Seeds: prior elicitation `set.seed(20261117)`; everything else `set.seed(20261117 + id)`.
* Hjorth variates: X = min(U1^(-1/alpha) - 1, sqrt(-2 log U2 / lambda)), U1, U2 iid U(0,1).
* Censoring: the s smallest of the k strengths of each system are kept, sorted.
* MLE: damped Newton-Raphson (the log-likelihood is concave). Maxima on the boundary
  (a parameter equal to 0) are kept, and their frequency is reported.
* ACI: delta method with central differences h = 1e-5 max(1, theta_j). Boot-p: B = 500.
* Prior: gamma, moment-matched to the MLEs of 1000 past samples with 20 systems each.
* MCMC: 2 chains x 5000 iterations, burn-in 500, thinning 5 (1800 draws of R per data set).
  Chain 1 starts at the MLE and chain 2 at the prior mean. The proposal sd is the asymptotic
  s.e. of the MLE, capped at the prior sd.
* Bayes estimates: posterior mean; LINEX with c = 1 (c = 0.05 also saved). 95% HPD intervals
  (Chen-Shao). Gelman-Rubin statistic of R_{s,k} from the two chains.
* AB = mean |R_hat - R|, MSE = mean (R_hat - R)^2, AW = mean width,
  CP = proportion of intervals containing the true R.
