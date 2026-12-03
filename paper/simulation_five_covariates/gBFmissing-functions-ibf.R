## =====================================================================
## gBFmissing-functions-ibf.R
## Bayesian variable selection in the normal linear model with missing
## covariates. Notation as in the paper:
##   y          response (n-vector, fully observed)
##   X          n x p covariate matrix, missing entries coded as NA
##   I_miss     rows of X with at least one missing entry
##   nu         (mu, Sigma), parameters of the covariate model x_i ~ N_p(mu, Sigma)
##   X^(j)      j-th completed design, j = 1, ..., J
##   gamma      model, i.e. a subset of the columns of X; M_0 = intercept only
##   B_{gamma0} Bayes factor of M_gamma against M_0
## Two families of Bayes factors are provided:
##   (i)  imputed g'-prior  beta_gamma | sigma ~ N(0, g' sigma^2 Sigma_gamma^{-1}),
##        with g' = 1 or g' = n (Garcia-Donato et al., 2025, Bayesian Analysis);
##        the argument g.value below is g'.
##   (ii) imputed intrinsic Bayes factor (Algorithm 1 of the paper), built on
##        the default prior pi^N(beta_0, beta_gamma, sigma^2) proportional to 1/sigma^2.
## Only base R is used.
## =====================================================================

## log of the mean of exp(v), computed stably
logmeanexp <- function(v) { mx <- max(v); mx + log(mean(exp(v - mx))) }

## ---------------------------------------------------------------------
## Data augmentation for nu = (mu, Sigma) under pi(mu, Sigma) propto |Sigma|^{-(p+1)/2}.
##   P-step: Sigma | X ~ IW(n - 1, S),  mu | Sigma, X ~ N(xbar, Sigma / n)
##   I-step: x_{i,b} | x_{i,a}, nu ~ N(mu_b + S_ba S_aa^{-1}(x_{i,a} - mu_a),
##                                     S_bb - S_ba S_aa^{-1} S_ab)
## Any missingness pattern is allowed (rows sharing a pattern are imputed together).
## Returns the same structure as the earlier version of this function:
##   rX.imput (n x p x J), rSigma (p x p x J), rmu (p x J).
## ---------------------------------------------------------------------
MC.imputation <- function(X, J = 50, burn = 200, thin = 5) {
  X <- as.matrix(X); n <- nrow(X); p <- ncol(X)
  R <- is.na(X)
  Xc <- X
  for (k in 1:p) Xc[R[, k], k] <- mean(X[, k], na.rm = TRUE)      # starting values
  pat  <- apply(R, 1, function(r) paste(as.integer(r), collapse = ""))
  rows <- split(which(rowSums(R) > 0), pat[rowSums(R) > 0])       # rows by pattern
  out  <- list(rX.imput = array(0, c(n, p, J)), rSigma = array(0, c(p, p, J)),
               rmu = matrix(0, p, J))
  j <- 0
  for (it in 1:(burn + J * thin)) {
    xbar  <- colMeans(Xc)
    S     <- crossprod(sweep(Xc, 2, xbar))
    Sigma <- solve(rWishart(1, n - 1, solve(S))[, , 1])
    mu    <- xbar + drop(crossprod(chol(Sigma / n), rnorm(p)))
    for (ii in rows) {
      b <- R[ii[1], ]; a <- !b
      W  <- Sigma[b, a, drop = FALSE] %*% solve(Sigma[a, a, drop = FALSE])
      cm <- sweep(Xc[ii, a, drop = FALSE], 2, mu[a]) %*% t(W)
      cm <- sweep(cm, 2, mu[b], "+")
      cv <- Sigma[b, b, drop = FALSE] - W %*% Sigma[a, b, drop = FALSE]
      Xc[ii, b] <- cm + matrix(rnorm(length(ii) * sum(b)), length(ii)) %*% chol(cv)
    }
    if (it > burn && (it - burn) %% thin == 0) {
      j <- j + 1
      out$rX.imput[, , j] <- Xc; out$rSigma[, , j] <- Sigma; out$rmu[, j] <- mu
    }
  }
  out
}

## ---------------------------------------------------------------------
## Bayes factors for one complete data set (y, X_gamma)
## ---------------------------------------------------------------------

## log B_{gamma0}(y | X) when beta_gamma | sigma ~ N(0, sigma^2 V) and
## pi(beta_0, sigma^2) propto 1/sigma^2; Xg holds the columns of gamma.
logB.g <- function(y, Xg, V) {
  Xc <- sweep(Xg, 2, colMeans(Xg)); yc <- y - mean(y)
  A  <- crossprod(Xc); b <- crossprod(Xc, yc); S0 <- sum(yc^2)
  -0.5 * determinant(diag(ncol(Xg)) + V %*% A, logarithm = TRUE)$modulus[1] +
    (length(y) - 1) / 2 * (log(S0) - log(S0 - drop(crossprod(b, solve(A + solve(V), b)))))
}

## log B^N_{gamma0}(y | X) under the default priors pi^N(beta, sigma^2) propto 1/sigma^2 in both models:
##   lgamma(k/2) - lgamma((n-1)/2) + (p/2) log(pi) - (1/2) log|Xc'Xc|
##   - (k/2) log RSS_gamma + ((n-1)/2) log S_yy,           k = n - 1 - p_gamma.
## Returns NA when Xc is rank deficient (improper training sample).
logBN <- function(y, Xg) {
  n <- length(y); p <- ncol(Xg); k <- n - 1 - p
  Xc <- sweep(Xg, 2, colMeans(Xg)); yc <- y - mean(y)
  q  <- qr(Xc)
  if (q$rank < p) return(NA_real_)
  S0 <- sum(yc^2); RSS <- S0 - sum(qr.qty(q, yc)[1:p]^2)
  lgamma(k / 2) - lgamma((n - 1) / 2) + p / 2 * log(pi) -
    sum(log(abs(diag(qr.R(q))))) - k / 2 * log(RSS) + (n - 1) / 2 * log(S0)
}

## ---------------------------------------------------------------------
## Bayes factors of model gamma (column indices M1) over the J imputations
## ---------------------------------------------------------------------

## Conventional imputed prior, V = g Sigma_gamma^{-1}:
## B_{gamma0} = J^{-1} sum_j B_{gamma0}(y | X^(j), Sigma^(j)). Returns the log.
gBF.missing.var.sel <- function(y, M1, imputation.list, g.value = 1) {
  J <- dim(imputation.list$rSigma)[3]
  lB <- sapply(1:J, function(j) {
    Xg <- imputation.list$rX.imput[, M1, j, drop = FALSE]
    Sg <- matrix(imputation.list$rSigma[M1, M1, j], length(M1))
    logB.g(y, matrix(Xg, nrow(Xg)), g.value * solve(Sg))
  })
  logmeanexp(lB)
}

## Imputed intrinsic Bayes factor (Algorithm 1):
##   B^I_{gamma0} = J^{-1} sum_j B^N_{gamma0}(y | X^(j)) * L^{-1} sum_l B^N_{0gamma}(d^(l,j)),
## where d^(l,j) = (y, X^(j)_gamma) restricted to the rows of the l-th minimal
## training sample, of size b_gamma = p_gamma + 2, drawn from I_miss. If
## |I_miss| < b_gamma the training samples are drawn from all rows.
## The same L proper training samples are used for every imputation.
## Returns the log.
IBF.missing.var.sel <- function(y, M1, imputation.list, I.miss, L = 50) {
  J <- dim(imputation.list$rSigma)[3]; n <- length(y)
  b <- length(M1) + 2
  X1 <- matrix(imputation.list$rX.imput[, M1, 1], n)
  ## draw L proper (full-rank) training samples from 'pool'
  draw.ts <- function(pool) {
    ts <- list(); tries <- 0
    while (length(ts) < L && tries < 20 * L) {
      tries <- tries + 1
      d <- pool[sample.int(length(pool), b)]
      if (qr(sweep(X1[d, , drop = FALSE], 2, colMeans(X1[d, , drop = FALSE])))$rank == length(M1))
        ts[[length(ts) + 1]] <- d
    }
    ts
  }
  ts <- if (length(I.miss) >= b) draw.ts(I.miss) else list()
  if (length(ts) == 0) ts <- draw.ts(1:n)      # fallback: all rows
  lB <- sapply(1:J, function(j) {
    Xg <- matrix(imputation.list$rX.imput[, M1, j], n)
    corr <- -sapply(ts, function(d) logBN(y[d], Xg[d, , drop = FALSE]))
    logBN(y, Xg) + logmeanexp(corr[is.finite(corr)])
  })
  logmeanexp(lB)
}

## ---------------------------------------------------------------------
## Enumeration of the 2^p models
## ---------------------------------------------------------------------

## Posterior probabilities from log B_{gamma0}, with the prior on the model space
## Pr(M_gamma) propto 1 / choose(p, p_gamma) (Scott and Berger, 2010).
post.prob <- function(logBF, models) {
  lw <- logBF - lchoose(ncol(models), rowSums(models))
  w  <- exp(lw - max(lw)); w / sum(w)
}

## All models: rows of 0/1 indicators, null model first
all.models <- function(p, names = NULL) {
  m <- as.matrix(expand.grid(rep(list(0:1), p)))
  m <- m[order(rowSums(m)), , drop = FALSE]
  dimnames(m) <- list(NULL, names); m
}

## Conventional imputed prior with g = g.value, for all models.
## Returns a 2^p x (p + 2) matrix: indicators, log BF against M_0, postprob.
Bvs.missing <- function(y, X, imputation.list, g.value = 1) {
  models <- all.models(ncol(X), colnames(X))
  logBF  <- c(0, apply(models[-1, , drop = FALSE], 1, function(m)
    gBF.missing.var.sel(y, which(m == 1), imputation.list, g.value)))
  cbind(models, logBF = logBF, postprob = post.prob(logBF, models))
}

## Imputed intrinsic Bayes factor, for all models (same output as Bvs.missing)
Bvs.missing.ibf <- function(y, X, imputation.list, L = 50) {
  models <- all.models(ncol(X), colnames(X))
  I.miss <- which(rowSums(is.na(X)) > 0)
  logBF  <- c(0, apply(models[-1, , drop = FALSE], 1, function(m)
    IBF.missing.var.sel(y, which(m == 1), imputation.list, I.miss, L)))
  cbind(models, logBF = logBF, postprob = post.prob(logBF, models))
}

## ---------------------------------------------------------------------
## Median probability model and its prediction error on a test sample
## ---------------------------------------------------------------------

## Inclusion probabilities and median probability model (MPM)
mpm <- function(modelsprob) {
  p <- ncol(modelsprob) - 2
  incl <- colSums(modelsprob[, 1:p, drop = FALSE] * modelsprob[, "postprob"])
  list(inclprob = incl, mpm = as.integer(incl > 0.5))
}

## MSE of the MPM on (y.test, X.test): least squares fit of the MPM on each
## completed training design X^(j); predictions are averaged over j.
mse.mpm <- function(sel, y, imputation.list, y.test, X.test) {
  J  <- dim(imputation.list$rSigma)[3]
  Xt <- cbind(1, as.matrix(X.test)[, sel == 1, drop = FALSE])
  pred <- rowMeans(sapply(1:J, function(j) {
    Xj <- cbind(1, imputation.list$rX.imput[, sel == 1, j])
    Xt %*% qr.coef(qr(Xj), y)
  }))
  mean((y.test - pred)^2)
}
