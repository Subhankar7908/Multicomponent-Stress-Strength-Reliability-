## ===========================================================================
## run_simulation.R -- Monte Carlo study of Section 5 (Tables 1 and 2)
##
## Usage:  Rscript run_simulation.R <config_id> [N]
##         config_id = 1..24 (see CONFIGS below), N replications (default 2000)
## Output: results/config_XX.csv (one row of summary measures)
##
## Settings:
## * (alpha, beta, lambda) = (0.75, 0.5, 1.5), (1.5, 0.75, 2); strength
##   ~ HD(alpha, lambda), stress ~ HD(alpha, beta); (s,k) = (1,3), (2,5);
##   m = 10, 20, ..., 60; Type-II censoring (s smallest strengths observed)
## * MLE: damped Newton-Raphson; ACI: delta method (95%)
## * Boot-p: parametric percentile bootstrap, B = 500
## * Prior: gamma, moment matching to MLEs of 1000 past samples (20 systems)
## * MCMC: 2 chains x 5000 iterations, burn-in 500, thinning 5 (1800 draws)
##   chain 1 starts at the MLE, chain 2 at the prior mean;
##   proposal sd = asymptotic s.e. of the MLE, capped at the prior sd
## * Bayes: posterior mean (SELF), LINEX c = 1 and c = 0.05,
##   95% Chen-Shao HPD, Gelman-Rubin PSRF of R from the two chains
## * AB = mean |R_hat - R|, MSE = mean (R_hat - R)^2, AW = mean width,
##   CP = proportion of intervals containing R
## * Seeds: prior elicitation set.seed(20261117); data etc. set.seed(20261117 + id)
## ===========================================================================
source("mssr_hjorth.R")

PARAMS <- list(c(alpha = 0.75, beta = 0.5, lam = 1.5), c(alpha = 1.5, beta = 0.75, lam = 2))
SK <- list(c(1, 3), c(2, 5))
MS <- seq(10, 60, by = 10)
CONFIGS <- list()
for (p in PARAMS) for (sk in SK) for (m in MS)
  CONFIGS[[length(CONFIGS) + 1]] <- list(p = p, s = sk[1], k = sk[2], m = m)

N_ITER <- 5000; BURN <- 500; THIN <- 5; B_BOOT <- 500

run_config <- function(cid, N = 2000, seed = 20261117) {
  cf <- CONFIGS[[cid]]
  a <- cf$p[["alpha"]]; b <- cf$p[["beta"]]; l <- cf$p[["lam"]]
  s <- cf$s; k <- cf$k; m <- cf$m
  Rtrue <- R_sk(a, l, b, s, k)
  t0 <- proc.time()[3]

  ## prior hyper-parameters (own seed, identical for all m)
  set.seed(seed)
  pr <- elicit_prior(a, l, b, s, k)
  pmean <- pr$shape / pr$rate; psd <- sqrt(pr$shape) / pr$rate

  set.seed(seed + cid)
  ## data and MLE
  dat <- gen_data(N, m, s, k, a, l, b)
  S <- suff(dat$Z, dat$Y, k)
  fit <- mle(S); th <- fit$th
  aci <- aci_R(th, S, s, k)

  ## Boot-p
  bt <- bootp_R(th, m, s, k, B = B_BOOT)

  ## Bayes: two chains per data set
  V <- inv3(-hess(th, S))
  sd <- suppressWarnings(sqrt(V[, 1:3]))
  for (j in 1:3) sd[, j] <- ifelse(is.finite(sd[, j]) & sd[, j] > 0, pmin(sd[, j], psd[j]), psd[j])
  start1 <- sweep(th, 2, 0.05 * pmean, pmax)
  start2 <- matrix(pmean, N, 3, byrow = TRUE)
  S2 <- list(A = rbind(S$A, S$A), B = rbind(S$B, S$B), C1 = c(S$C1, S$C1),
             C2 = c(S$C2, S$C2), C3 = c(S$C3, S$C3))
  mh <- mh_sampler(S2, rbind(start1, start2), rbind(sd, sd), pr$shape, pr$rate,
                   N_ITER, BURN, THIN)
  nd <- dim(mh$draws)[2]
  Rd <- R_sk(as.vector(mh$draws[, , 1]), as.vector(mh$draws[, , 2]),
             as.vector(mh$draws[, , 3]), s, k)
  Rd <- matrix(Rd, 2 * N, nd)                       # rows: chains
  Rpool <- cbind(Rd[1:N, ], Rd[N + 1:N, ])          # N x 1800
  Rch <- array(c(Rd[1:N, ], Rd[N + 1:N, ]), c(N, nd, 2))
  Rch <- aperm(Rch, c(1, 3, 2))                     # [data set, chain, draw]
  R_se <- rowMeans(Rpool)
  R_lf1 <- linex(Rpool, 1); R_lf005 <- linex(Rpool, 0.05)
  h <- hpd(Rpool)
  gr <- psrf(Rch)

  AB <- function(e) mean(abs(e - Rtrue)); MSE <- function(e) mean((e - Rtrue)^2)
  AW <- function(lo, hi) mean(hi - lo); CP <- function(lo, hi) mean(lo <= Rtrue & Rtrue <= hi)
  res <- data.frame(id = cid, alpha = a, beta = b, lambda = l, s = s, k = k, m = m, N = N,
    R_true = Rtrue,
    MLE_AB = AB(aci$R), MLE_MSE = MSE(aci$R), MLE_bias = mean(aci$R - Rtrue),
    SE_AB = AB(R_se), SE_MSE = MSE(R_se),
    LF1_AB = AB(R_lf1), LF1_MSE = MSE(R_lf1), LF005_AB = AB(R_lf005), LF005_MSE = MSE(R_lf005),
    ACI_AW = AW(aci$lower, aci$upper), ACI_CP = CP(aci$lower, aci$upper),
    BOOT_AW = AW(bt$lower, bt$upper), BOOT_CP = CP(bt$lower, bt$upper),
    HPD_AW = AW(h$lower, h$upper), HPD_CP = CP(h$lower, h$upper),
    GR_mean = mean(gr), GR_max = max(gr), boundary_mle = mean(!fit$conv),
    acc_alpha = mean(mh$accept[, 1]), acc_lambda = mean(mh$accept[, 2]), acc_beta = mean(mh$accept[, 3]),
    seconds = proc.time()[3] - t0)
  dir.create("results", showWarnings = FALSE)
  write.csv(res, sprintf("results/config_%02d.csv", cid), row.names = FALSE)
  res
}

if (sys.nframe() == 0) {
  args <- commandArgs(trailingOnly = TRUE)
  cid <- as.integer(args[1]); N <- if (length(args) > 1) as.integer(args[2]) else 2000
  r <- run_config(cid, N)
  print(signif(r, 4))
}
