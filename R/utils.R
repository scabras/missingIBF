## =====================================================================
## Internal helpers of missingIBF. Notation as in the paper:
##   y            response (n-vector), X  n x p covariate matrix with NAs
##   gamma        a model, i.e. a subset of the columns of X; M_0 = intercept only
##   m^N_gamma    marginal likelihood with the default prior 1/sigma^2
##   nu           (mu, Sigma), parameters of the imputation model x_i ~ N_p(mu, Sigma)
## =====================================================================

## log of the mean of exp(v), ignoring NAs; NA if every value is NA
logmeanexp <- function(v) {
  v <- v[!is.na(v)]
  if (!length(v)) return(NA_real_)
  mx <- max(v)
  if (mx == -Inf) return(-Inf)
  mx + log(mean(exp(v - mx)))
}

## centred cross-products of (X, y): A = Xc'Xc, b = Xc'yc, S0 = yc'yc
cross_prod <- function(X, y) {
  Xc <- X - rep(colMeans(X), each = nrow(X))
  yc <- y - mean(y)
  list(A = crossprod(Xc), b = drop(crossprod(Xc, yc)), S0 = sum(yc^2), n = length(y))
}

## log m^N_gamma(y | X) for the models whose column indices are the elements
## of the list 'idx', with the default prior pi^N(beta_0, beta_gamma, sigma^2)
## proportional to 1/sigma^2:
##   log m^N = lgamma(k/2) - (k/2) log(pi) - (1/2) log(n) - (1/2) log|A_gg|
##             - (k/2) log(RSS_gamma),        k = n - p_gamma - 1.
## NA when A_gg is singular (the sample is not a proper training sample).
log_mN <- function(cp, idx) {
  vapply(idx, function(s) {
    k <- cp$n - length(s) - 1
    if (!length(s))
      return(lgamma(k / 2) - k / 2 * log(pi) - 0.5 * log(cp$n) - k / 2 * log(cp$S0))
    R <- tryCatch(chol(cp$A[s, s, drop = FALSE]), error = function(e) NULL)
    if (is.null(R)) return(NA_real_)
    rss <- cp$S0 - sum(backsolve(R, cp$b[s], transpose = TRUE)^2)
    if (!(rss > 0)) return(NA_real_)
    lgamma(k / 2) - k / 2 * log(pi) - 0.5 * log(cp$n) - sum(log(diag(R))) -
      k / 2 * log(rss)
  }, numeric(1))
}

## Data augmentation for the normal imputation model x_i ~ N_p(mu, Sigma) with
## prior |Sigma|^{-(p+1)/2} (flat on mu), Appendix B.6 of the paper:
##   P-step: Sigma | X ~ IW(S, n - 1),  mu | Sigma, X ~ N_p(xbar, Sigma / n);
##   I-step: x_{i,mis} | x_{i,obs}, nu ~ conditional normal, one pattern at a time.
## Returns a list of J completed matrices X^(j).
impute_da <- function(X, J, burnin = 200, thin = 5) {
  n <- nrow(X); p <- ncol(X); M <- is.na(X)
  for (k in seq_len(p)) X[M[, k], k] <- mean(X[!M[, k], k])     # starting values
  inc  <- which(rowSums(M) > 0)
  rows <- split(inc, apply(M[inc, , drop = FALSE] * 1L, 1, paste, collapse = ""))
  out  <- vector("list", J)
  for (it in seq_len(burnin + J * thin)) {
    xbar  <- colMeans(X)
    Sigma <- solve(stats::rWishart(1, n - 1, solve(crossprod(X - rep(xbar, each = n))))[, , 1])
    mu    <- xbar + drop(crossprod(chol(Sigma / n), stats::rnorm(p)))
    for (i in rows) {
      u <- M[i[1], ]; o <- !u; ni <- length(i)
      if (any(o)) {
        B  <- solve(Sigma[o, o, drop = FALSE], Sigma[o, u, drop = FALSE])
        cm <- (X[i, o, drop = FALSE] - rep(mu[o], each = ni)) %*% B + rep(mu[u], each = ni)
        cv <- Sigma[u, u, drop = FALSE] - Sigma[u, o, drop = FALSE] %*% B
      } else {                                   # all covariates missing in these rows
        cm <- matrix(mu, ni, p, byrow = TRUE); cv <- Sigma
      }
      X[i, u] <- cm + matrix(stats::rnorm(ni * sum(u)), ni) %*% chol(cv)
    }
    if (it > burnin && (it - burnin) %% thin == 0) out[[(it - burnin) / thin]] <- X
  }
  out
}

## 0/1 matrix of the models (one row per model), null model first.
## 'models' is NULL (all 2^p models), a list of character vectors of covariate
## names (or of column indices), or a 0/1 matrix with one column per covariate.
model_matrix <- function(models, vars) {
  p <- length(vars)
  if (is.null(models)) {                         # all 2^p models
    G <- as.matrix(expand.grid(rep(list(0L:1L), p)))
    dimnames(G) <- list(NULL, vars)
    return(G[order(rowSums(G)), , drop = FALSE])
  } else if (is.list(models) && !is.data.frame(models)) {
    G <- t(vapply(models, function(m) {
      if (is.numeric(m)) m <- vars[m]
      if (!all(m %in% vars))
        stop("unknown covariates in 'models': ", paste(setdiff(m, vars), collapse = ", "))
      as.integer(vars %in% m)
    }, integer(p)))
  } else {
    G <- as.matrix(models)
    if (ncol(G) != p) stop("'models' must have one column per covariate")
    if (!is.null(colnames(G))) {
      if (!setequal(colnames(G), vars))
        stop("the column names of 'models' must be the covariates of the formula")
      G <- G[, vars, drop = FALSE]
    }
    if (!all(G %in% c(0, 1))) stop("'models' must contain 0/1 indicators")
  }
  G <- matrix(as.integer(G), ncol = p, dimnames = list(NULL, vars))
  G <- unique(rbind(0L, G))                      # null model added, duplicates removed
  G[order(rowSums(G)), , drop = FALSE]
}

## labels of the models: "x1 + x3", or "Null model"
model_labels <- function(G) {
  apply(G, 1, function(g)
    if (any(g == 1)) paste(colnames(G)[g == 1], collapse = " + ") else "Null model")
}

## log prior probabilities of the models (up to a constant):
##   "Constant"    : uniform, P(M_gamma) = 1 / number of models;
##   "ScottBerger" : P(M_gamma) = 1 / {(p + 1) choose(p, p_gamma)} (Scott and Berger, 2010).
log_prior_models <- function(G, prior.models) {
  if (prior.models == "Constant") return(rep(0, nrow(G)))
  p <- ncol(G)
  -log(p + 1) - lchoose(p, rowSums(G))
}
