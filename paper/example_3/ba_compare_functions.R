## =====================================================================
## ba_compare_functions.R
## Comparison, on a small data set, of the intrinsic priors of the paper
## with the imputed g'-prior of Garcia-Donato et al. (2025, Bayesian Analysis).
## Notation as in the paper. Only base R is used.
## =====================================================================

## log of the mean of exp(v), computed stably
logmeanexp <- function(v) { mx <- max(v); mx + log(mean(exp(v - mx))) }

## Data augmentation for nu = (mu, Sigma) under pi(mu, Sigma) propto |Sigma|^{-(p+1)/2}
## (Appendix B.6, Section 3.1), with p = 2 covariates, x1 missing on the rows 'miss', x2 complete.
## Returns J draws of the completed design X^(j) and of Sigma^(j).
da_draws <- function(X, miss, J, burn = 500) {
  n <- nrow(X); Xc <- X; Xc[miss, 1] <- mean(X[-miss, 1])
  out <- vector("list", J)
  for (it in 1:(burn + J)) {
    xbar  <- colMeans(Xc)
    S     <- crossprod(sweep(Xc, 2, xbar))                       # scatter matrix
    Sigma <- solve(rWishart(1, n - 1, solve(S))[, , 1])          # P-step: IW(S, n-1)
    mu    <- xbar + drop(t(chol(Sigma / n)) %*% rnorm(2))
    cm <- mu[1] + Sigma[1, 2] / Sigma[2, 2] * (Xc[miss, 2] - mu[2])   # I-step, Eq. (condimp)
    cv <- Sigma[1, 1] - Sigma[1, 2]^2 / Sigma[2, 2]
    Xc[miss, 1] <- rnorm(length(miss), cm, sqrt(cv))
    if (it > burn) out[[it - burn]] <- list(X = Xc, Sigma = Sigma)
  }
  out
}

## log B_{gamma 0}(y | X) for complete data when beta_gamma | sigma ~ N(0, sigma^2 V)
## and (beta0, sigma) have the default prior; X holds the columns of the model.
logB_V <- function(y, X, V) {
  X  <- as.matrix(X); Xc <- sweep(X, 2, colMeans(X)); yc <- y - mean(y)
  A  <- crossprod(Xc); b <- crossprod(Xc, yc); S0 <- sum(yc^2); p <- ncol(X)
  -0.5 * determinant(diag(p) + V %*% A, logarithm = TRUE)$modulus[1] +
    (length(y) - 1) / 2 * (log(S0) - log(S0 - drop(crossprod(b, solve(A + solve(V), b)))))
}

## log Bayes factors of the model with columns 'cols' against M_0 for four priors:
##  g1, gn  : imputed g'-prior N(0, g' sigma^2 Sigma^{-1}), g' = 1 and g' = n,
##            expectation over the joint draws (X^(j), Sigma^(j))  [BA, Eq. (24)]
##  ip_cond : conditional intrinsic prior t_2(0, sigma^2 Sigma^{-1}, 2)  [Corollary 9]
##  ip_BP   : intrinsic prior pi^N B* (Berger-Pericchi form): scale (1+C^2)/2
##            Both intrinsic priors use Approach 2: Sigma' drawn from pi(nu | X_(0)),
##            and the t_2 is a scale mixture with w ~ Exp(1).
bf_four_priors <- function(y, draws, cols, K) {
  n <- length(y); J <- length(draws)
  out <- matrix(NA, J, 4, dimnames = list(NULL, c("g1", "gn", "ip_cond", "ip_BP")))
  for (j in 1:J) {
    Xg   <- draws[[j]]$X[, cols, drop = FALSE]
    Sinv <- solve(draws[[j]]$Sigma[cols, cols, drop = FALSE])
    idx  <- sample.int(J, K, replace = TRUE); w <- rexp(K); v <- rcauchy(K)^2
    lc <- lb <- numeric(K)
    for (k in 1:K) {
      Sp    <- solve(draws[[idx[k]]]$Sigma[cols, cols, drop = FALSE])
      lc[k] <- logB_V(y, Xg, Sp / w[k])
      lb[k] <- logB_V(y, Xg, (1 + v[k]) / (2 * w[k]) * Sp)
    }
    out[j, ] <- c(logB_V(y, Xg, Sinv), logB_V(y, Xg, n * Sinv),
                  logmeanexp(lc), logmeanexp(lb))
  }
  out
}

## Marginal prior density of beta_1 in the model {x1}, given sigma = 1, averaged
## over the posterior draws of Sigma_11 (the variance of x1): four priors.
prior_beta1 <- function(b, s11, n) {
  t2 <- function(b, lam2) (1 + b^2 / (2 * lam2))^(-3 / 2) / (2 * sqrt(2 * lam2))
  v  <- rcauchy(length(s11))^2
  cbind(g1      = rowMeans(sapply(s11, function(s) dnorm(b, 0, sqrt(1 / s)))),
        gn      = rowMeans(sapply(s11, function(s) dnorm(b, 0, sqrt(n / s)))),
        ip_cond = rowMeans(sapply(s11, function(s) t2(b, 1 / s))),
        ip_BP   = rowMeans(mapply(function(s, vv) t2(b, (1 + vv) / (2 * s)), s11, v)))
}
