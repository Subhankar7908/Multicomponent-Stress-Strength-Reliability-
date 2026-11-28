## figure1.R -- Figure 1: posterior densities for one simulated data set,
## (alpha, beta, lambda) = (0.75, 0.5, 1.5), (s, k) = (1, 3), m = 10.
## Same prior elicitation and M-H settings as run_simulation.R.
source("mssr_hjorth.R")
a <- 0.75; b <- 0.5; l <- 1.5; s <- 1; k <- 3; m <- 10

set.seed(20261117); pr <- elicit_prior(a, l, b, s, k)
pmean <- pr$shape / pr$rate; psd <- sqrt(pr$shape) / pr$rate
set.seed(1)
dat <- gen_data(1, m, s, k, a, l, b); S <- suff(dat$Z, dat$Y, k)
th <- mle(S)$th
sd <- suppressWarnings(sqrt(inv3(-hess(th, S))[, 1:3]))
sd <- ifelse(is.finite(sd) & sd > 0, pmin(sd, psd), psd)
S2 <- list(A = rbind(S$A, S$A), B = rbind(S$B, S$B), C1 = rep(S$C1, 2), C2 = rep(S$C2, 2), C3 = rep(S$C3, 2))
mh <- mh_sampler(S2, rbind(pmax(th, 0.05 * pmean), pmean), rbind(sd, sd), pr$shape, pr$rate, 5000, 500, 1)
post <- rbind(mh$draws[1, , ], mh$draws[2, , ])

pdf("figure1.pdf", width = 12, height = 3.4)
par(mfrow = c(1, 3), mar = c(4.5, 4.5, 2, 1))
for (j in 1:3) {
  col <- c(1, 3, 2)[j]                       # panels: alpha, beta, lambda
  plot(density(post[, col]), main = paste0("(", letters[j], ")"),
       xlab = c(expression(alpha), expression(beta), expression(lambda))[j],
       ylab = "Posterior density", lwd = 1.5, col = "steelblue")
  abline(v = c(a, b, l)[j], lty = 2, col = "grey40")
}
dev.off()
cat("MLE:", round(th, 4), " acceptance:", round(colMeans(mh$accept), 2),
    " posterior means (alpha, lambda, beta):", round(colMeans(post), 4), "\n")
