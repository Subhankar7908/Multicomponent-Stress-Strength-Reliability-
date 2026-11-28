## test_engine.R -- validation checks for mssr_hjorth.R
source("mssr_hjorth.R")
set.seed(1)

## (1) generator against the Hjorth CDF
for (p in list(c(0.75, 1.5), c(0.75, 0.5), c(1.5, 2), c(1.5, 0.75), c(3.44, 55.8))) {
  x <- rhjorth(2e5, p[1], p[2])
  pv <- suppressWarnings(ks.test(x, function(t) 1 - (1 + t)^(-p[1]) * exp(-p[2] * t^2 / 2))$p.value)
  cat(sprintf("generator HD(%.2f, %.2f): KS p-value = %.3f\n", p[1], p[2], pv))
}

## (2) quadrature against adaptive integration
Rq <- function(a, l, b, s, k) {
  Sz <- function(y) (1 + y)^(-a) * exp(-l * y^2 / 2)
  f  <- function(y) (a + b * y * (1 + y)) * (1 + y)^(-(a + 1)) * exp(-b * y^2 / 2)
  integrate(function(y) pbinom(s - 1, k, Sz(y), lower.tail = FALSE) * f(y),
            0, Inf, rel.tol = 1e-12, subdivisions = 1000)$value
}
err <- 0
for (p in list(c(0.75, 1.5, 0.5), c(1.5, 2, 0.75), c(3.44, 14.47, 55.8), c(0.2, 0.05, 0.03), c(8, 0.1, 100)))
  for (sk in list(c(1, 3), c(2, 5), c(3, 5)))
    err <- max(err, abs(R_sk(p[1], p[2], p[3], sk[1], sk[2]) - Rq(p[1], p[2], p[3], sk[1], sk[2])))
cat("max |R_sk - integrate| =", format(err, digits = 3), "\n")
cat("true R_{s,k}:", round(c(R_sk(0.75, 1.5, 0.5, 1, 3), R_sk(0.75, 1.5, 0.5, 2, 5),
                            R_sk(1.5, 2, 0.75, 1, 3), R_sk(1.5, 2, 0.75, 2, 5)), 4), "\n")

## (3) MLE against Nelder-Mead (optim) on simulated data
dat <- gen_data(5, 30, 2, 5, 0.75, 1.5, 0.5)
S <- suff(dat$Z, dat$Y, 5)
f <- mle(S)
for (i in 1:3) {
  Si <- subS(S, i)
  o <- optim(log(f$th[i, ] * 1.3), function(q) -loglik(matrix(exp(q), 1), Si),
             control = list(reltol = 1e-14, maxit = 20000))
  cat("NR:", round(f$th[i, ], 5), "  Nelder-Mead:", round(exp(o$par), 5), "\n")
}

## (4) real data: should give alpha=3.4437, lambda=14.4664, beta=55.8408, R=0.6683
Zfull <- rbind(c(0.006, 0.060, 0.226, 0.162, 0.230), c(0.004, 0.182, 0.224, 0.030, 0.276),
               c(0.154, 0.048, 0.216, 0.176, 1.340), c(0.052, 0.228, 0.650, 0.110, 0.484))
Z <- array(t(apply(Zfull, 1, sort))[, 1:3], c(1, 4, 3)); Y <- matrix(c(0.018, 0.100, 0.240, 0.136), 1)
S <- suff(Z, Y, 5); f <- mle(S); a <- aci_R(f$th, S, 3, 5)
cat("real data MLE:", round(f$th, 4), " R =", round(a$R, 4),
    " ACI = (", round(a$lower, 4), ",", round(a$upper, 4), ")\n")

## (5) MLE convergence / boundary frequency at m = 10
dat <- gen_data(5000, 10, 1, 3, 0.75, 1.5, 0.5)
tm <- system.time(f <- mle(suff(dat$Z, dat$Y, 3)))
cat("m=10: interior maxima", mean(f$conv), " time", round(tm[3], 2), "s\n")
