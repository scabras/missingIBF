## =====================================================================
## example4_functions.R
## Example 4 (Section 5.6 of the paper): one covariate x ~ N(nu1, nu2^2) that
## may predict the response and its own missingness. Four models M_{gamma delta}:
##   y_i = beta0 + gamma beta1 x_i + e_i,  e_i ~ N(0, sigma^2),
##   P(M_i = 1 | x_i) = expit(phi0 + delta phi1 x_i).
## Route (b) of Algorithm 2: for every model the parameters are drawn by
## adaptive random-walk Metropolis (Haario et al., 2001), with the observed-data
## likelihood integrated row by row: for a missing x_i the factors
## N(y_i | beta0 + beta1 x_i, sigma^2) N(x_i | nu1, nu2^2) give a normal density
## for x_i and the logistic factor is integrated by Gauss-Hermite quadrature.
## The marginal likelihood is estimated by bridge sampling (Meng and Wong, 1996)
## with a multivariate Student-t_4 approximation of the posterior.
## Parameters: theta = (nu1, log nu2, beta0, log sigma, [beta1], phi0, [phi1]).
## Priors: flat on (nu1, log nu2, beta0, log sigma), and on phi0 when delta = 0;
## intrinsic priors, as finite mixtures with K0 components (Approach 2), on
## beta1 and on (phi0, phi1) when delta = 1.
## Also: exact sampler of the standardised intrinsic prior of the mechanism
## (Theorem 16), used for Figure 3.
## Only base R is used.
## =====================================================================

logmeanexp <- function(v) { mx <- max(v); mx + log(mean(exp(v - mx))) }
logaddexp  <- function(a, b) pmax(a, b) + log1p(exp(-abs(a - b)))

## nodes and weights of Gauss-Hermite quadrature for int f(x) exp(-x^2) dx
gh_rule <- function(m) {
  J <- matrix(0, m, m); i <- seq_len(m - 1)
  J[cbind(i, i + 1)] <- J[cbind(i + 1, i)] <- sqrt(i / 2)
  e <- eigen(J, symmetric = TRUE)
  list(x = e$values, w = sqrt(pi) * e$vectors[1, ]^2)
}

## sorted rows of a K x 3 matrix
sort3 <- function(Z) {
  lo <- pmin(Z[, 1], Z[, 2], Z[, 3]); hi <- pmax(Z[, 1], Z[, 2], Z[, 3])
  cbind(lo, rowSums(Z) - lo - hi, hi)
}

## Finite-mixture intrinsic priors (Algorithm 2, line 1), with
## nu' = (nu1', nu2'^2) drawn from pi(nu | x_obs) under pi(nu1, nu2^2) propto (nu2^2)^{-1}:
##   response : beta1 | sigma^2 ~ N(0, g_k sigma^2), g_k = (1 + C_k^2) / (2 nu2'^2 w_k),
##              C_k standard Cauchy, w_k ~ Exp(1)            [Remark 4, Corollary 9]
##   mechanism: pi^I(phi) = mean_k {L_(1,0,1)(phi) + L_(0,1,0)(phi)} / (2 m^N(design_k)),
##              design_k: 3 sorted draws from N(nu1', nu2'^2)  [Theorem 16, Corollary 15]
fixed_priors <- function(x0, K0) {
  n0 <- length(x0); S0 <- sum((x0 - mean(x0))^2)
  s2 <- 1 / rgamma(K0, (n0 - 1) / 2, S0 / 2)
  n1 <- rnorm(K0, mean(x0), sqrt(s2 / n0))
  g  <- (1 + rcauchy(K0)^2) / (2 * s2 * rexp(K0))
  xs <- sort3(n1 + sqrt(s2) * matrix(rnorm(3 * K0), K0))
  d1 <- xs[, 2] - xs[, 1]; d2 <- xs[, 3] - xs[, 2]; D <- d1 + d2
  list(g = g, xs = xs, lm1 = log(pi^2 * (d1^2 + d2^2 + D^2) / (12 * d1 * d2 * D)))
}

## log intrinsic prior density of the mechanism at the rows of P = (phi0, phi1)
logpi_mech <- function(P, pr) {
  e  <- lapply(1:3, function(j) P[, 1] + outer(P[, 2], pr$xs[, j]))
  a  <- plogis(e[[1]], log.p = TRUE) + plogis(e[[2]], lower.tail = FALSE, log.p = TRUE) +
        plogis(e[[3]], log.p = TRUE)                                   # labelling (1, 0, 1)
  b  <- plogis(e[[1]], lower.tail = FALSE, log.p = TRUE) + plogis(e[[2]], log.p = TRUE) +
        plogis(e[[3]], lower.tail = FALSE, log.p = TRUE)               # labelling (0, 1, 0)
  lv <- logaddexp(a, b) - log(2) - rep(pr$lm1, each = nrow(P))
  mx <- apply(lv, 1, max)
  mx + log(rowMeans(exp(lv - mx)))
}

## log posterior density (up to a constant) of model (gam, dlt), vectorised over
## the rows of a matrix of parameters (a vector is one row)
make_logpost <- function(y, x, M, pr, gam, dlt, gh) {
  o  <- M == 0; yo <- y[o]; xo <- x[o]; ym <- y[!o]; nm <- length(ym)
  lw <- log(gh$w / sqrt(pi)); d <- 5 + gam + dlt
  function(Th) {
    Th <- matrix(Th, ncol = d); N <- nrow(Th)
    n1 <- Th[, 1]; n2 <- exp(Th[, 2]); b0 <- Th[, 3]; s <- exp(Th[, 4])
    b1 <- if (gam) Th[, 5] else numeric(N)
    f0 <- Th[, 5 + gam]; f1 <- if (dlt) Th[, 6 + gam] else numeric(N)
    ## observed rows: N(y | b0 + b1 x, s^2) N(x | nu1, nu2^2) {1 - expit(f0 + f1 x)}
    out <- rowSums(matrix(dnorm(rep(yo, each = N), b0 + outer(b1, xo), s, log = TRUE), N)) +
           rowSums(matrix(dnorm(rep(xo, each = N), n1, n2, log = TRUE), N)) +
           rowSums(plogis(f0 + outer(f1, xo), lower.tail = FALSE, log.p = TRUE))
    ## missing rows: N(y | b0 + b1 nu1, s^2 + b1^2 nu2^2) int N(x | m_i, v) expit(f0 + f1 x) dx
    vy  <- s^2 + b1^2 * n2^2
    out <- out + rowSums(matrix(dnorm(rep(ym, each = N), b0 + b1 * n1, sqrt(vy), log = TRUE), N))
    mi  <- n1 + (b1 * n2^2 / vy) * (matrix(ym, N, nm, byrow = TRUE) - (b0 + b1 * n1))
    v   <- n2^2 * s^2 / vy
    acc <- NULL
    for (r in seq_along(gh$x)) {
      t_r <- lw[r] + plogis(f0 + f1 * (mi + sqrt(2 * v) * gh$x[r]), log.p = TRUE)
      acc <- if (is.null(acc)) t_r else logaddexp(acc, t_r)
    }
    out <- out + rowSums(acc)
    ## intrinsic priors
    if (gam) {
      lg <- matrix(dnorm(matrix(b1, N, length(pr$g)), 0, sqrt(outer(s^2, pr$g)), log = TRUE), N)
      mx <- apply(lg, 1, max)
      out <- out + mx + log(rowMeans(exp(lg - mx)))
    }
    if (dlt) out <- out + logpi_mech(cbind(f0, f1), pr)
    out
  }
}

## adaptive random-walk Metropolis: proposal covariance 2.38^2/d times the
## covariance of the draws, updated every 250 iterations during the burn-in
mh_adaptive <- function(lp, th0, N, burn = 3000) {
  d <- length(th0); th <- th0; l <- lp(th); Lc <- diag(0.1, d)
  hist <- matrix(NA_real_, burn, d); out <- matrix(NA_real_, N, d)
  for (it in 0:(burn + N - 1)) {
    if (it >= 500 && it < burn && it %% 250 == 0)
      Lc <- t(chol(cov(hist[seq_len(it), , drop = FALSE]) * 2.38^2 / d + diag(1e-8, d)))
    prop <- th + drop(Lc %*% rnorm(d)); lpn <- lp(prop)
    if (is.finite(lpn) && log(runif(1)) < lpn - l) { th <- prop; l <- lpn }
    if (it < burn) hist[it + 1, ] <- th else out[it - burn + 1, ] <- th
  }
  out
}

## log marginal likelihood by bridge sampling with a multivariate t_df
## approximation (mean and 1.3 x covariance of the draws), optimal bridge
## function, solved by fixed-point iteration
bridge_ml <- function(lp, draws, N2 = 6000, df = 4) {
  d  <- ncol(draws); mu <- colMeans(draws); Lc <- t(chol(cov(draws) * 1.3))
  lg <- function(T) {
    Q <- forwardsolve(Lc, t(T) - mu)
    lgamma((df + d) / 2) - lgamma(df / 2) - d / 2 * log(df * pi) - sum(log(diag(Lc))) -
      (df + d) / 2 * log1p(colSums(Q^2) / df)
  }
  G  <- sweep((matrix(rnorm(N2 * d), N2) / sqrt(rchisq(N2, df) / df)) %*% t(Lc), 2, mu, "+")
  D  <- draws[seq(1, nrow(draws), by = max(1, nrow(draws) %/% 6000)), , drop = FALSE]
  l1 <- lp(D) - lg(D); l2 <- lp(G) - lg(G); l2[!is.finite(l2)] <- -Inf
  s1 <- nrow(D) / (nrow(D) + N2); s2 <- 1 - s1; r <- median(l1)
  for (k in 1:500) {
    new <- logmeanexp(l2 - logaddexp(log(s1) + l2, log(s2) + r)) -
           logmeanexp(-logaddexp(log(s1) + l1, log(s2) + r))
    done <- abs(new - r) < 1e-9; r <- new
    if (done) break
  }
  r
}

## log Bayes factors of M10, M01, M11 against M00 for one data set
## (x is NA on the rows with M = 1)
analyse_ex4 <- function(y, x, M, K0 = 200, N = 12000, burn = 3000, nodes = 40) {
  o  <- M == 0
  pr <- fixed_priors(x[o], K0); gh <- gh_rule(nodes)
  base <- c(mean(x[o]), log(sd(x[o])), mean(y), log(sd(y)))
  lml <- sapply(list(c(0, 0), c(1, 0), c(0, 1), c(1, 1)), function(gd) {
    lp  <- make_logpost(y, x, M, pr, gd[1], gd[2], gh)
    th0 <- c(base, if (gd[1] == 1) 0, qlogis(mean(M)), if (gd[2] == 1) 0)
    bridge_ml(lp, mh_adaptive(lp, th0, N, burn))
  })
  setNames(lml - lml[1], c("M00", "M10", "M01", "M11"))
}

## Exact draws from the standardised intrinsic prior of psi = (psi0, zeta),
## q = 1 (Theorem 16 and Appendix E.4): an imaginary design of three N(0, 1)
## covariates, the labelling (1,0,1) or (0,1,0) with probability 1/2, and psi
## from the posterior given that training sample under the flat prior.
rip_logit <- function(N, over = 20) {
  out <- matrix(0, 0, 2, dimnames = list(NULL, c("psi0", "zeta")))
  while (nrow(out) < N) {
    B   <- (N * over) %/% 5
    xs  <- sort3(matrix(rnorm(3 * B), B))
    lam <- (xs[, 2] - xs[, 1]) / (xs[, 3] - xs[, 1])
    U   <- matrix(rlogis(3 * B), B)
    ## labelling (1,0,1): eta1 > U1, eta3 > U3 and (1 - lam) eta1 + lam eta3 < -U2
    Tt  <- -U[, 2] - (1 - lam) * U[, 1] - lam * U[, 3]
    w   <- pmax(Tt, 0)^2
    keep <- runif(B) < w / max(w)
    U <- U[keep, , drop = FALSE]; Tt <- Tt[keep]; lam <- lam[keep]; xs <- xs[keep, , drop = FALSE]
    ## uniform point in the triangle {s1, s3 >= 0, (1 - lam) s1 + lam s3 <= T}
    a <- runif(length(Tt)); b <- runif(length(Tt)); fl <- a + b > 1
    a[fl] <- 1 - a[fl]; b[fl] <- 1 - b[fl]
    e1 <- U[, 1] + a * Tt / (1 - lam); e3 <- U[, 3] + b * Tt / lam
    zeta <- (e3 - e1) / (xs[, 3] - xs[, 1]); psi0 <- e1 - zeta * xs[, 1]
    sg <- ifelse(runif(length(Tt)) < 0.5, 1, -1)          # labelling (0,1,0): sign change
    out <- rbind(out, cbind(psi0 = sg * psi0, zeta = sg * zeta))
  }
  out[seq_len(N), ]
}
