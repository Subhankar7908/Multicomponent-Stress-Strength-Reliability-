## real_data.R -- Section 6: software reliability data (Lyu, 1996),
## m = 4 systems, k = 5, Type-II censoring at the s = 3rd failure.
source("mssr_hjorth.R")
s <- 3; k <- 5
Zfull <- rbind(c(0.006, 0.060, 0.226, 0.162, 0.230),
               c(0.004, 0.182, 0.224, 0.030, 0.276),
               c(0.154, 0.048, 0.216, 0.176, 1.340),
               c(0.052, 0.228, 0.650, 0.110, 0.484))
Y <- matrix(c(0.018, 0.100, 0.240, 0.136), 1)
Zc <- t(apply(Zfull, 1, sort))[, 1:s]          # three smallest, sorted
cat("Observed (censored) strengths:\n"); print(Zc)
m <- nrow(Zc)
Z <- array(Zc, c(1, m, s))

S <- suff(Z, Y, k)
fit <- mle(S); th <- fit$th
a <- aci_R(th, S, s, k)
cat(sprintf("MLE (alpha, lambda, beta): %.4f %.4f %.4f  interior: %s\n", th[1], th[2], th[3], fit$conv))
cat(sprintf("R35 MLE %.4f  ACI (%.4f, %.4f)  se %.4f\n", a$R, a$lower, a$upper, a$se))
g <- qlogis(a$R); sg <- a$se / (a$R * (1 - a$R))
cat(sprintf("logit ACI (%.4f, %.4f)\n", plogis(g - 1.96 * sg), plogis(g + 1.96 * sg)))

## complete-data MLE for comparison (s = k)
Sc <- suff(array(t(apply(Zfull, 1, sort)), c(1, m, k)), Y, k)
thc <- mle(Sc)$th
cat(sprintf("complete-data R35: %.4f\n", R_sk(thc[1], thc[2], thc[3], s, k)))

set.seed(2026)
bt <- bootp_R(th, m, s, k, B = 1000)
cat(sprintf("Boot-p (B = 1000): (%.4f, %.4f)\n", bt$lower, bt$upper))

## Bayes: vague gamma priors, 4 chains x 30000, burn-in 5000, thinning 5
shape <- rep(1, 3); rate <- rep(1e-3, 3)
sd <- sqrt(inv3(-hess(th, S))[, 1:3])
starts <- rbind(th, th * 0.5, th * 1.5, th * c(2, 0.3, 0.6))
S4 <- list(A = S$A[rep(1, 4), ], B = S$B[rep(1, 4), ], C1 = rep(S$C1, 4), C2 = rep(S$C2, 4), C3 = rep(S$C3, 4))
mh <- mh_sampler(S4, starts, matrix(sd, 4, 3, byrow = TRUE), shape, rate, 30000, 5000, 5)
Rd <- matrix(R_sk(as.vector(mh$draws[, , 1]), as.vector(mh$draws[, , 2]),
                  as.vector(mh$draws[, , 3]), s, k), 4)            # 4 chains x 5000
cat("acceptance:", round(colMeans(mh$accept), 3), "\n")
gr <- sapply(1:3, function(j) psrf(array(mh$draws[, , j], c(1, dim(mh$draws)[1:2]))))
cat("PSRF alpha, lambda, beta:", round(gr, 4), "  R:", round(psrf(array(Rd, c(1, dim(Rd)))), 4), "\n")
Rp <- matrix(as.vector(Rd), 1)
h <- hpd(Rp)
cat(sprintf("Bayes SELF %.4f  LINEX c=1 %.4f  c=0.05 %.4f  HPD (%.4f, %.4f)\n",
            mean(Rp), linex(Rp, 1), linex(Rp, 0.05), h$lower, h$upper))
