## =====================================================================
## ibf_examples_functions.R
## Functions for Examples 1 and 2 of the paper (notation as in the paper).
##   - imputed IBF computed with Algorithm 1;
##   - Bayes factors computed with the intrinsic priors.
## Only base R is used.
## =====================================================================

## log of the mean of exp(v), computed stably
logmeanexp <- function(v) { mx <- max(v); mx + log(mean(exp(v - mx))) }

## ---------------------------------------------------------------------
## Example 1: M0: x_i ~ N(0, sigma^2), pi^N_0 = 1/sigma
##            M1: x_i ~ N(mu, sigma^2), pi^N_1 = 1/sigma^2
## ---------------------------------------------------------------------

## log B^N_10(x) for a complete sample, Eq. (ex1_BN)
logBN10_ex1 <- function(x) {
  n <- length(x); xbar <- mean(x); s2 <- sum((x - xbar)^2)
  0.5 * log(2 * pi / n) + (n / 2) * log1p(n * xbar^2 / s2)
}

## B^N_01(x^(l)) for training pairs (x_i, x_j), Eq. (ex1_marginals)
BN01_pair <- function(xi, xj) (xi - xj)^2 / (2 * sqrt(pi) * (xi^2 + xj^2))

## Draws of nu = (nu1, nu2^2) from pi(nu | x_(0)) under pi(nu1, nu2^2) propto (nu2^2)^(-3/2),
## i.e. the default prior 1/sigma^2 of M1 written for (mu, sigma^2): nu2^2 ~ IG(n0/2, S0/2), nu1 ~ N(xbar0, nu2^2/n0)
rpost_nu_ex1 <- function(x0, K = 1) {
  n0 <- length(x0); S0 <- sum((x0 - mean(x0))^2)
  nu2sq <- 1 / rgamma(K, shape = n0 / 2, rate = S0 / 2)
  list(nu1 = rnorm(K, mean(x0), sqrt(nu2sq / n0)), nu2sq = nu2sq)
}

## Algorithm 1 for Example 1. Training pairs: all pairs of rows of I_miss.
## Returns the log imputed IBF with the harmonic combination over imputations,
## Eq. (ex1_alg1) (B_hat), and with the arithmetic combination of Eq. (aibf) (B_AI).
ibf_alg1_ex1 <- function(x0, m, J) {
  pairs <- combn(m, 2)
  lB10 <- corr <- numeric(J)
  for (j in 1:J) {
    nu <- rpost_nu_ex1(x0)
    x1 <- rnorm(m, nu$nu1, sqrt(nu$nu2sq))            # imputed d_(1)^(j)
    lB10[j] <- logBN10_ex1(c(x0, x1))                  # B^N_10(x^(j))
    corr[j] <- mean(BN01_pair(x1[pairs[1, ]], x1[pairs[2, ]]))
  }
  c(B_hat = -logmeanexp(-lB10) + log(mean(corr)),
    B_AI  =  logmeanexp(lB10 + log(corr)))
}

## log Bayes factor with the intrinsic priors (ex1_prior) on the observed data:
## mu | sigma, v ~ N(0, sigma^2 / (2 v^2)), v ~ U(0,1)
logBI_ex1 <- function(x0) {
  n <- length(x0); xbar <- mean(x0); s2 <- sum((x0 - xbar)^2); A0 <- s2 + n * xbar^2
  f <- function(v) {
    g <- 1 / (2 * v^2)
    exp(-0.5 * log1p(n * g) + (n / 2) * (log(A0) - log(s2 + n * xbar^2 / (1 + n * g))))
  }
  log(integrate(f, 0, 1, rel.tol = 1e-10)$value)
}

## ---------------------------------------------------------------------
## Example 2: M0: y_i = beta0 + e_i;  M1: y_i = beta0 + beta1 x_i + e_i,
##            default priors 1/sigma^2; x missing on the rows I_miss.
## ---------------------------------------------------------------------

## centred sums of squares and products of a sample (y, x)
suff <- function(y, x) {
  xc <- x - mean(x); yc <- y - mean(y)
  c(S = sum(xc^2), Sxy = sum(xc * yc), Syy = sum(yc^2))
}

## log B^N_10(y | x) for a complete sample of size n (Appendix B.1)
logBN10_ex2 <- function(y, x) {
  n <- length(y); s <- suff(y, x); k <- n - 2
  RSS1 <- s[["Syy"]] - s[["Sxy"]]^2 / s[["S"]]
  (lgamma(k / 2) - k / 2 * log(pi) - 0.5 * log(n * s[["S"]]) - k / 2 * log(RSS1)) -
    (lgamma((n - 1) / 2) - (n - 1) / 2 * log(pi) - 0.5 * log(n) - (n - 1) / 2 * log(s[["Syy"]]))
}

## B^N_01(d^(l)) for training samples of size b = 3; rows of Y, X are samples
## (Appendix C.1: B^N_01 = sqrt(S RSS_1) / (pi RSS_0))
BN01_train <- function(Y, X) {
  Xc <- X - rowMeans(X); Yc <- Y - rowMeans(Y)
  S <- rowSums(Xc^2); Sxy <- rowSums(Xc * Yc); R0 <- rowSums(Yc^2)
  sqrt(S * (R0 - Sxy^2 / S)) / (pi * R0)
}

## Draws of nu = (nu1, nu2^2) from pi(nu | X_(0)) under pi(nu1, nu2^2) propto (nu2^2)^(-1)
## (Appendix C.6): nu2^2 ~ IG((n0-1)/2, S0/2), nu1 ~ N(xbar0, nu2^2/n0)
rpost_nu_ex2 <- function(x0, K = 1) {
  n0 <- length(x0); S0 <- sum((x0 - mean(x0))^2)
  nu2sq <- 1 / rgamma(K, shape = (n0 - 1) / 2, rate = S0 / 2)
  list(nu1 = rnorm(K, mean(x0), sqrt(nu2sq / n0)), nu2sq = nu2sq)
}

## log B_10 for a complete sample when beta1 | sigma^2 ~ N(0, g sigma^2)
## and (beta0, sigma^2) have the default prior (g-prior with G = g S)
logBg <- function(s, n, g) {
  R2 <- s[["Sxy"]]^2 / (s[["S"]] * s[["Syy"]]); G <- g * s[["S"]]
  (n - 2) / 2 * log1p(G) - (n - 1) / 2 * log1p(G * (1 - R2))
}

## Example 2: four log Bayes factors for one data set
##  B_AI : arithmetic imputed IBF, Eq. (aibf) / Algorithm 1, all training
##         triples of I_miss, observed y
##  B_EI : expected imputed IBF, Eq. (eiibf): K imaginary training samples
##         generated from M1 at posterior draws of theta, covariates at nu'
##  B_I  : B^I_10, intrinsic prior pi^N_1 B* of Eq. (ip_miss) (BP form)
##  B_Ic : B^{I,c}_10, conditional intrinsic prior of Proposition 7 (Student-t_2)
bf_ex2 <- function(y, x, miss, J, K) {
  n <- length(y); m <- length(miss); x0 <- x[-miss]
  trip <- combn(miss, 3)
  out <- matrix(NA, J, 4, dimnames = list(NULL, c("B_AI", "B_EI", "B_I", "B_Ic")))
  for (j in 1:J) {
    nu <- rpost_nu_ex2(x0)
    xj <- x; xj[miss] <- rnorm(m, nu$nu1, sqrt(nu$nu2sq))      # imputed X^(j)
    lB <- logBN10_ex2(y, xj); s <- suff(y, xj)
    ## Algorithm 1: training rows from I_miss, observed y, imputed x
    Ytr <- matrix(y[trip], ncol = 3, byrow = TRUE)
    Xtr <- matrix(xj[trip], ncol = 3, byrow = TRUE)
    ## expected version: theta ~ pi^N_1(theta | y, X^(j)), nu' ~ pi(nu | X_(0))
    RSS1 <- s[["Syy"]] - s[["Sxy"]]^2 / s[["S"]]
    s2 <- 1 / rgamma(K, shape = (n - 2) / 2, rate = RSS1 / 2)
    b1 <- rnorm(K, s[["Sxy"]] / s[["S"]], sqrt(s2 / s[["S"]]))
    nup <- rpost_nu_ex2(x0, K)
    Xt <- matrix(rnorm(3 * K, nup$nu1, sqrt(nup$nu2sq)), K, 3)
    Yt <- b1 * Xt + sqrt(s2) * matrix(rnorm(3 * K), K, 3)       # beta0 cancels
    ## intrinsic priors as scale mixtures: beta1 ~ N(0, g sigma^2)
    g_I  <- (1 + rcauchy(K)^2) / (2 * rpost_nu_ex2(x0, K)$nu2sq * rexp(K))
    g_Ic <- 1 / (rpost_nu_ex2(x0, K)$nu2sq * rexp(K))
    out[j, ] <- c(lB + log(mean(BN01_train(Ytr, Xtr))),
                  lB + log(mean(BN01_train(Yt, Xt))),
                  logmeanexp(logBg(s, n, g_I)),
                  logmeanexp(logBg(s, n, g_Ic)))
  }
  apply(out, 2, logmeanexp)
}
