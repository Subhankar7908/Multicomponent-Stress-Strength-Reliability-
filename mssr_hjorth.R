## ===========================================================================
## mssr_hjorth.R
## Inference for the multicomponent stress-strength reliability R_{s,k} under
## the two-parameter Hjorth model with Type-II censoring.  Base R only.
##
## Model: strength Z ~ HD(alpha, lambda), stress Y ~ HD(alpha, beta),
##        S(x) = (1+x)^(-a) * exp(-l x^2 / 2),  x > 0.
## For each of m systems, k strengths are tested and the test stops at the
## s-th failure: the s smallest strengths are observed (sorted) and the other
## k-s are right-censored at the s-th one.  The stress is fully observed.
##
## All routines work on a batch of data sets at once (rows = data sets,
## bootstrap samples or MCMC chains); theta is an n x 3 matrix with columns
## (alpha, lambda, beta).
## ===========================================================================

## ---------------------------------------------------------------------------
## 1. Random variate generation
## ---------------------------------------------------------------------------
## S(x) = (1+x)^(-a) * exp(-l x^2/2) is the product of a Lomax and a Rayleigh
## survival function, so X = min(U1^(-1/a) - 1, sqrt(-2 log U2 / l)) ~ HD(a, l).
## a and l may be vectors (recycled along n).
rhjorth <- function(n, a, l) {
  x1 <- expm1(-log(runif(n)) / a)
  x2 <- sqrt(-2 * log(runif(n)) / l)
  pmin(x1, x2)
}

## nrep Type-II censored MSSR data sets.
## Returns list(Z = array nrep x m x s (s smallest strengths, sorted),
##              Y = matrix nrep x m (stresses)).
## a, l, b are scalars or vectors of length nrep.
gen_data <- function(nrep, m, s, k, a, l, b) {
  a <- rep_len(a, nrep); l <- rep_len(l, nrep); b <- rep_len(b, nrep)
  ## strengths: (nrep*m) x k matrix, row = (replication, system)
  N <- nrep * m
  Zmat <- matrix(rhjorth(N * k, rep(a, m * k), rep(l, m * k)), N, k)
  ## sort each row (vectorised) and keep the s smallest
  o <- order(rep(seq_len(N), k), as.vector(Zmat))
  Zs <- matrix(as.vector(Zmat)[o], N, k, byrow = TRUE)[, 1:s, drop = FALSE]
  Z <- array(Zs, dim = c(nrep, m, s))
  Y <- matrix(rhjorth(nrep * m, rep(a, m), rep(b, m)), nrep, m)
  list(Z = Z, Y = Y)
}

## ---------------------------------------------------------------------------
## 2. Log-likelihood, score, Hessian
## ---------------------------------------------------------------------------
## Up to an additive constant, the log-likelihood (10) is
##   l = -lam*C1 - beta*C3 - alpha*C2 + sum log(alpha + lam*A) + sum log(alpha + beta*B),
## A = z(1+z), B = y(1+y), C1 = (sum z^2 + (k-s) sum z_s^2)/2, C3 = sum y^2/2,
## C2 = sum log(1+z) + sum log(1+y) + (k-s) sum log(1+z_s).
suff <- function(Z, Y, k) {
  n <- dim(Z)[1]; m <- dim(Z)[2]; s <- dim(Z)[3]
  zs <- matrix(Z[, , s], n, m)
  Zm <- matrix(Z, n, m * s)
  list(A  = Zm * (1 + Zm),
       B  = Y * (1 + Y),
       C1 = 0.5 * (rowSums(Zm^2) + (k - s) * rowSums(zs^2)),
       C3 = 0.5 * rowSums(Y^2),
       C2 = rowSums(log1p(Zm)) + rowSums(log1p(Y)) + (k - s) * rowSums(log1p(zs)))
}

subS <- function(S, idx)
  list(A = S$A[idx, , drop = FALSE], B = S$B[idx, , drop = FALSE],
       C1 = S$C1[idx], C2 = S$C2[idx], C3 = S$C3[idx])

loglik <- function(th, S) {
  a <- th[, 1]; l <- th[, 2]; b <- th[, 3]
  v <- suppressWarnings(-l * S$C1 - b * S$C3 - a * S$C2 +
         rowSums(log(a + l * S$A)) + rowSums(log(a + b * S$B)))
  v[th[, 1] <= 0 | th[, 2] <= 0 | th[, 3] <= 0 | is.nan(v)] <- -Inf
  v
}

score <- function(th, S) {
  a <- th[, 1]; l <- th[, 2]; b <- th[, 3]
  dA <- 1 / (a + l * S$A); dB <- 1 / (a + b * S$B)
  cbind(rowSums(dA) + rowSums(dB) - S$C2,
        rowSums(S$A * dA) - S$C1,
        rowSums(S$B * dB) - S$C3)
}

## Hessian elements (Appendix A); returned as columns h11,h22,h33,h12,h13,h23
hess <- function(th, S) {
  a <- th[, 1]; l <- th[, 2]; b <- th[, 3]
  dA2 <- 1 / (a + l * S$A)^2; dB2 <- 1 / (a + b * S$B)^2
  cbind(h11 = -rowSums(dA2) - rowSums(dB2),
        h22 = -rowSums(S$A^2 * dA2),
        h33 = -rowSums(S$B^2 * dB2),
        h12 = -rowSums(S$A * dA2),
        h13 = -rowSums(S$B * dB2),
        h23 = 0)
}

## inverse of symmetric 3x3 matrices given by columns (p11,p22,p33,p12,p13,p23)
inv3 <- function(P) {
  a <- P[, 1]; b <- P[, 2]; c <- P[, 3]; d <- P[, 4]; e <- P[, 5]; f <- P[, 6]
  det <- a * (b * c - f^2) - d * (d * c - e * f) + e * (d * f - b * e)
  cbind(i11 = (b * c - f^2) / det, i22 = (a * c - e^2) / det, i33 = (a * b - d^2) / det,
        i12 = (e * f - d * c) / det, i13 = (d * f - b * e) / det, i23 = (d * e - a * f) / det)
}
## y = M x for symmetric M stored as columns (m11,m22,m33,m12,m13,m23)
mv3 <- function(M, x)
  cbind(M[, 1] * x[, 1] + M[, 4] * x[, 2] + M[, 5] * x[, 3],
        M[, 4] * x[, 1] + M[, 2] * x[, 2] + M[, 6] * x[, 3],
        M[, 5] * x[, 1] + M[, 6] * x[, 2] + M[, 3] * x[, 3])

## ---------------------------------------------------------------------------
## 3. Maximum likelihood
## ---------------------------------------------------------------------------
## The log-likelihood is concave.  Phase 1: damped Newton-Raphson in theta with
## a fraction-to-boundary rule and Armijo step-halving.  Phase 2 (rows pushed
## against the boundary): saddle-free Newton in log(theta).  'conv' is TRUE
## when the Newton decrement g'(-H)^{-1}g < tol (interior maximum); otherwise
## the maximum is on the boundary (a parameter -> 0 with negative score).
mle <- function(S, th0 = NULL, maxit = 60, tol = 1e-9) {
  n <- length(S$C1)
  th <- if (is.null(th0))
    cbind(rep(0.5, n), ncol(S$A) / (4 * S$C1), ncol(S$B) / (4 * S$C3)) else th0
  ll <- loglik(th, S)
  conv <- stall <- rep(FALSE, n)
  for (it in seq_len(maxit)) {
    act <- which(!conv & !stall)
    if (!length(act)) break
    Sa <- subS(S, act); ta <- th[act, , drop = FALSE]
    g <- score(ta, Sa)
    d <- mv3(inv3(-hess(ta, Sa)), g)
    dec <- rowSums(g * d)
    done <- dec < tol
    conv[act[done]] <- TRUE
    ratio <- ifelse(d < 0, -ta / d, Inf)
    t <- pmin(1, 0.95 * pmin(ratio[, 1], ratio[, 2], ratio[, 3]))
    lla <- ll[act]
    for (h in 1:50) {
      new <- ta + t * d
      lln <- loglik(new, Sa)
      ok <- (lln >= lla + 1e-4 * t * dec) | done
      if (all(ok)) break
      t <- ifelse(ok, t, t / 2)
    }
    upd <- !done & is.finite(lln) & lln >= lla
    th[act[upd], ] <- new[upd, ]
    ll[act[upd]] <- lln[upd]
    stall[act[!done & t < 1e-6]] <- TRUE
  }
  rest <- which(!conv)
  if (length(rest)) {
    r2 <- mle_log(subS(S, rest), pmax(th[rest, , drop = FALSE], 1e-2))
    th[rest, ] <- r2$th; conv[rest] <- r2$conv
  }
  list(th = th, conv = conv)
}

## Phase 2: Newton in phi = log(theta) when the Hessian is negative definite,
## scaled steepest ascent otherwise; stops at an interior maximum (Newton
## decrement < tol) or when the log-likelihood no longer increases (boundary).
mle_log <- function(S, th, maxit = 100, tol = 1e-9) {
  n <- nrow(th); phi <- log(th); ll <- loglik(th, S)
  conv <- stop <- rep(FALSE, n)
  for (it in seq_len(maxit)) {
    act <- which(!conv & !stop)
    if (!length(act)) break
    Sa <- subS(S, act); ta <- exp(phi[act, , drop = FALSE])
    g <- score(ta, Sa); H <- hess(ta, Sa)
    c_now <- rowSums(g * mv3(inv3(-H), g)) < tol
    conv[act[c_now]] <- TRUE
    gp <- ta * g
    ## negative Hessian in phi = log(theta), stored as (n11,n22,n33,n12,n13,n23)
    Nn <- cbind(-(ta[, 1]^2 * H[, 1] + gp[, 1]), -(ta[, 2]^2 * H[, 2] + gp[, 2]),
                -(ta[, 3]^2 * H[, 3] + gp[, 3]), -ta[, 1] * ta[, 2] * H[, 4],
                -ta[, 1] * ta[, 3] * H[, 5], -ta[, 2] * ta[, 3] * H[, 6])
    det2 <- Nn[, 1] * Nn[, 2] - Nn[, 4]^2
    det3 <- Nn[, 1] * (Nn[, 2] * Nn[, 3] - Nn[, 6]^2) - Nn[, 4] * (Nn[, 4] * Nn[, 3] - Nn[, 5] * Nn[, 6]) +
            Nn[, 5] * (Nn[, 4] * Nn[, 6] - Nn[, 2] * Nn[, 5])
    pd <- Nn[, 1] > 0 & det2 > 0 & det3 > 0
    ## Newton direction where the Hessian is negative definite,
    ## scaled gradient (steepest ascent) direction elsewhere
    d <- gp / (abs(Nn[, 1]) + abs(Nn[, 2]) + abs(Nn[, 3]) + 1e-12)
    if (any(pd)) d[pd, ] <- mv3(inv3(Nn[pd, , drop = FALSE]), gp[pd, , drop = FALSE])
    dec <- rowSums(gp * d)
    t <- pmin(1, 2 / pmax(abs(d[, 1]), abs(d[, 2]), abs(d[, 3]), 1e-12))
    lla <- ll[act]
    for (h in 1:50) {
      new <- phi[act, , drop = FALSE] + t * d
      lln <- loglik(exp(new), Sa)
      ok <- (lln >= lla + 1e-4 * t * dec) | c_now
      if (all(ok)) break
      t <- ifelse(ok, t, t / 2)
    }
    upd <- !c_now & is.finite(lln) & lln >= lla
    stop[act[!c_now & (lln - lla < 1e-12)]] <- TRUE
    phi[act[upd], ] <- new[upd, ]
    ll[act[upd]] <- lln[upd]
  }
  list(th = exp(phi), conv = conv)
}

## ---------------------------------------------------------------------------
## 4. R_{s,k} by Gauss-Legendre quadrature
## ---------------------------------------------------------------------------
## Gauss-Legendre nodes/weights on [0,1] (Golub-Welsch)
gauss_legendre01 <- function(n) {
  i <- seq_len(n - 1); bb <- i / sqrt(4 * i^2 - 1)
  J <- matrix(0, n, n); J[cbind(i, i + 1)] <- bb; J[cbind(i + 1, i)] <- bb
  e <- eigen(J, symmetric = TRUE)
  o <- order(e$values)
  list(x = (e$values[o] + 1) / 2, w = (2 * e$vectors[1, o]^2) / 2)
}
.GL <- gauss_legendre01(160)

## R_{s,k} = int P(Bin(k, S_Z(y)) >= s) f_Y(y) dy, vectorised over parameters.
## Integration on [0, U] (U beyond the 1 - 1e-15 stress quantile) with
## y = exp(w log(1+U)) - 1, w in [0,1], and 160-point Gauss-Legendre.
R_sk <- function(a, l, b, s, k, chunk = 20000) {
  n <- max(length(a), length(l), length(b))
  a <- rep_len(a, n); l <- rep_len(l, n); b <- rep_len(b, n)
  out <- numeric(n)
  for (st in seq(1, n, by = chunk)) {
    id <- st:min(n, st + chunk - 1)
    aa <- a[id]; ll <- l[id]; bb <- b[id]
    U <- pmin(expm1(pmin(34.6 / aa, 50)), sqrt(2 * 34.6 / bb), 1e8)
    L <- log1p(U)
    y <- expm1(outer(L, .GL$x))
    jac <- (1 + y) * L
    ly <- log1p(y)
    fY <- (aa + bb * y * (1 + y)) * exp(-(aa + 1) * ly - bb * y^2 / 2)
    Sz <- exp(-aa * ly - ll * y^2 / 2)
    P <- matrix(pbinom(s - 1, k, Sz, lower.tail = FALSE), nrow(Sz))
    out[id] <- as.vector((P * fY * jac) %*% .GL$w)
  }
  out
}

## ---------------------------------------------------------------------------
## 5. Classical intervals
## ---------------------------------------------------------------------------
## Delta-method ACI: R_hat -/+ z sqrt(D I^{-1} D'), D by central differences
## with step h*max(1, theta_j) (forward difference at the boundary).
aci_R <- function(th, S, s, k, level = 0.95, h = 1e-5) {
  z <- qnorm(0.5 + level / 2)
  R <- R_sk(th[, 1], th[, 2], th[, 3], s, k)
  V <- inv3(-hess(th, S))
  D <- matrix(0, nrow(th), 3)
  for (j in 1:3) {
    hj <- h * pmax(1, th[, j])
    tp <- tm <- th
    tp[, j] <- th[, j] + hj
    tm[, j] <- ifelse(th[, j] > hj, th[, j] - hj, th[, j])
    D[, j] <- (R_sk(tp[, 1], tp[, 2], tp[, 3], s, k) -
               R_sk(tm[, 1], tm[, 2], tm[, 3], s, k)) / (tp[, j] - tm[, j])
  }
  se <- sqrt(rowSums(D * mv3(V, D)))
  list(R = R, lower = R - z * se, upper = R + z * se, se = se)
}

## Parametric percentile bootstrap (Boot-p) for R_{s,k}: for each row of th,
## B data sets are generated from the fitted model under the same Type-II
## censoring, re-estimated by ML, and the empirical quantiles of R* returned.
bootp_R <- function(th, m, s, k, B = 500, level = 0.95) {
  n <- nrow(th); lo <- hi <- numeric(n); g <- 1 - level
  for (i in seq_len(n)) {
    dat <- gen_data(B, m, s, k, th[i, 1], th[i, 2], th[i, 3])
    fb <- mle(suff(dat$Z, dat$Y, k), matrix(th[i, ], B, 3, byrow = TRUE))
    Rb <- sort(R_sk(fb$th[, 1], fb$th[, 2], fb$th[, 3], s, k))
    lo[i] <- Rb[floor(B * g / 2) + 1]
    hi[i] <- Rb[ceiling(B * (1 - g / 2))]
  }
  list(lower = lo, upper = hi)
}

## ---------------------------------------------------------------------------
## 6. Bayesian inference
## ---------------------------------------------------------------------------
## Gamma hyper-parameters (shape b_j, rate a_j) by moment matching to the MLEs
## of npast past Type-II censored samples with mpast systems each.
elicit_prior <- function(a, l, b, s, k, npast = 1000, mpast = 20) {
  dat <- gen_data(npast, mpast, s, k, a, l, b)
  th <- mle(suff(dat$Z, dat$Y, k))$th
  mu <- colMeans(th); v <- apply(th, 2, var)
  list(shape = mu^2 / v, rate = mu / v)
}

logpost <- function(th, S, shape, rate) {
  lp <- loglik(th, S)
  pos <- th[, 1] > 0 & th[, 2] > 0 & th[, 3] > 0
  lp[pos] <- lp[pos] + as.vector(log(th[pos, , drop = FALSE]) %*% (shape - 1) -
                                 th[pos, , drop = FALSE] %*% rate)
  lp[!pos] <- -Inf
  lp
}

## Component-wise random-walk Metropolis-Hastings, vectorised over chains.
## Candidate theta* ~ N(theta^(j-1), sd^2), accepted with probability
## min{1, pi(theta*|.)/pi(theta^(j-1)|.)}; non-positive candidates have zero
## density and are rejected.  Keeps draws burn+thin, burn+2*thin, ...
## Returns list(draws = array [chain, kept draw, parameter], accept = n x 3).
mh_sampler <- function(S, th0, prop_sd, shape, rate, n_iter, burn = 0, thin = 1) {
  th <- th0; nc <- nrow(th)
  lp <- logpost(th, S, shape, rate)
  keep <- seq(burn + thin, n_iter, by = thin)
  kflag <- seq_len(n_iter) %in% keep
  out <- array(NA_real_, c(nc, length(keep), 3)); kk <- 0
  acc <- matrix(0, nc, 3)
  for (it in seq_len(n_iter)) {
    for (cc in 1:3) {
      prop <- th
      prop[, cc] <- th[, cc] + prop_sd[, cc] * rnorm(nc)
      lpp <- logpost(prop, S, shape, rate)
      ok <- log(runif(nc)) < (lpp - lp)
      th[ok, cc] <- prop[ok, cc]; lp[ok] <- lpp[ok]
      acc[, cc] <- acc[, cc] + ok
    }
    if (kflag[it]) { kk <- kk + 1; out[, kk, ] <- th }
  }
  list(draws = out, accept = acc / n_iter)
}

## Chen & Shao (1999) HPD interval: shortest of [x_(j), x_(j+floor(level*M))].
## x: matrix (rows = data sets, columns = M draws).
hpd <- function(x, level = 0.95) {
  x <- t(apply(x, 1, sort)); M <- ncol(x); w <- floor(level * M)
  widths <- x[, (1 + w):M, drop = FALSE] - x[, 1:(M - w), drop = FALSE]
  j <- max.col(-widths, ties.method = "first")
  r <- seq_len(nrow(x))
  list(lower = x[cbind(r, j)], upper = x[cbind(r, j + w)])
}

## Gelman-Rubin PSRF; chains: array [data set, chain, draw]
psrf <- function(chains) {
  n <- dim(chains)[3]
  W  <- apply(apply(chains, c(1, 2), var), 1, mean)
  Bn <- apply(apply(chains, c(1, 2), mean), 1, var)
  sqrt(((n - 1) / n * W + Bn) / W)
}

## Bayes estimate under LINEX loss L(d) = exp(c d) - c d - 1, d = est - theta:
## -(1/c) log E[exp(-c theta) | data]; x: matrix (rows = data sets).
linex <- function(x, c) {
  mx <- apply(-c * x, 1, max)
  -(log(rowMeans(exp(-c * x - mx))) + mx) / c
}
