## =====================================================================
## ozone_mnar_functions.R
## Ozone data with covariates missing not at random (MNAR). The methods of
## ozone_functions.R, which assume an ignorable mechanism, are compared with
## the selection model of Section 5 of the paper (Algorithm 2, data-
## augmentation route), which selects at the same time the covariates of the
## response and, for every incomplete column k, a logistic mechanism that is
## either MCAR (delta_k = 0) or depends on x_k itself (delta_k = 1, q = 1).
## Notation as in the paper: gamma = response model, delta_k = mechanism of
## column k, K = incomplete columns, nu = (mu, Sigma), psi_k = (psi_0k, zeta_k)
## = standardised logistic coefficients (Theorem 16), K0 prior components.
## =====================================================================
source("ozone_functions.R")
if (!exists("ignorable_methods"))
  stop("ozone_functions.R is an old version: replace it with the one that defines ",
       "ignorable_methods() (sent with the MNAR scripts)")

## ---- MNAR missing values ---------------------------------------------------
## self-masking mechanism: P(M_ik = 1) = expit(psi_0k + zeta z_ik), with z_ik
## the standardised x_ik; psi_0k gives an expected proportion pmiss of NAs
make_mnar <- function(dat, pmiss, zeta, vars = paste0("x", 6:10)) {
  for (v in vars) {
    z  <- drop(scale(dat[[v]]))
    a0 <- uniroot(function(a) mean(plogis(a + zeta * z)) - pmiss, c(-30, 30))$root
    dat[[v]][runif(nrow(dat)) < plogis(a0 + zeta * z)] <- NA
  }
  dat
}

## ---- intrinsic prior of the mechanism (Theorem 16, Corollary 15) -------------
## nodes and weights of Gauss-Hermite quadrature (Golub-Welsch)
gh_rule <- function(m) {
  J <- matrix(0, m, m); i <- seq_len(m - 1)
  J[cbind(i, i + 1)] <- J[cbind(i + 1, i)] <- sqrt(i / 2)
  e <- eigen(J, symmetric = TRUE)
  list(x = e$values, w = sqrt(pi) * e$vectors[1, ]^2)
}

## K0m imaginary minimal training designs: 3 standardised covariates each, with
## log m^N_delta of Eq. (logit_q1), the same for both proper labellings
ip_logit_designs <- function(K0m) {
  Z  <- t(apply(matrix(rnorm(3 * K0m), K0m), 1, sort))
  d1 <- Z[, 2] - Z[, 1]; d2 <- Z[, 3] - Z[, 2]; D <- d1 + d2
  list(Z = Z, lmN = log(pi^2 * (d1^2 + d2^2 + D^2) / (12 * d1 * d2 * D)))
}

## log intrinsic prior density of psi at the rows of Psi: average over the
## designs of {L_(1,0,1)(psi) + L_(0,1,0)(psi)} / (2 m^N_delta), Eq. (ip_logit)
log_ip_logit <- function(Psi, des) {
  K0m <- nrow(des$Z)
  e  <- lapply(1:3, function(j) outer(Psi[, 1], rep(1, K0m)) + outer(Psi[, 2], des$Z[, j]))
  l1 <- lapply(e, plogis, log.p = TRUE)                        # log expit
  l0 <- lapply(e, plogis, lower.tail = FALSE, log.p = TRUE)    # log (1 - expit)
  a  <- l1[[1]] + l0[[2]] + l1[[3]]                            # labelling (1, 0, 1)
  b  <- l0[[1]] + l1[[2]] + l0[[3]]                            # labelling (0, 1, 0)
  lc <- pmax(a, b) + log1p(exp(-abs(a - b))) - log(2) - rep(des$lmN, each = nrow(Psi))
  mx <- apply(lc, 1, max)
  mx + log(rowMeans(exp(lc - mx)))
}

## log likelihood of the 0/1 indicators M of one column at the rows of Psi
loglik_logit <- function(Psi, z, M) {
  eta <- outer(Psi[, 1], rep(1, length(z))) + outer(Psi[, 2], z)
  drop(plogis(eta, log.p = TRUE) %*% M + plogis(eta, lower.tail = FALSE, log.p = TRUE) %*% (1 - M))
}

## mode and curvature of the logistic log likelihood plus a N(0, tau^2) ridge,
## used only to centre the quadrature (and stay finite if the data are separated)
logit_mode <- function(z, M, start = c(0, 0), tau = 10) {
  W <- cbind(1, z); psi <- start
  for (it in 1:30) {
    p <- plogis(drop(W %*% psi))
    H <- crossprod(W, W * (p * (1 - p))) + diag(2) / tau^2
    step <- drop(solve(H, crossprod(W, M - p) - psi / tau^2))
    psi <- psi + step
    if (max(abs(step)) < 1e-8) break
  }
  p <- plogis(drop(W %*% psi))
  list(psi = psi, H = crossprod(W, W * (p * (1 - p))) + diag(2) / tau^2)
}

## log B^I_{delta_k 0}(M_k | x_k) = log int L(psi) pi^I(psi) dpsi - log B(s, n - s),
## by product Gauss-Hermite quadrature centred at the mode
mech_bf <- function(z, M, des, gh, start) {
  md <- logit_mode(z, M, start)
  Lc <- t(chol(solve(md$H)))
  U  <- as.matrix(expand.grid(gh$x, gh$x))
  Psi <- sweep(sqrt(2) * U %*% t(Lc), 2, md$psi, "+")
  lf <- loglik_logit(Psi, z, M) + log_ip_logit(Psi, des) + rowSums(U^2) +
        as.vector(log(outer(gh$w, gh$w)))
  mx <- max(lf)
  list(logB = mx + log(sum(exp(lf - mx))) + log(2) + sum(log(diag(Lc))) -
         lbeta(sum(M), sum(1 - M)),
       psi = md$psi, Lc = Lc)
}

## log density of a bivariate Student-t with location m, scale Lc Lc^t, nu d.f.
ldt <- function(x, m, Lc, nu) {
  u <- forwardsolve(Lc, x - m); d <- length(x)
  lgamma((nu + d) / 2) - lgamma(nu / 2) - d / 2 * log(nu * pi) - sum(log(diag(Lc))) -
    (nu + d) / 2 * log1p(sum(u^2) / nu)
}

## joint update of (delta_k, psi_k) given the completed column, by independence
## Metropolis-Hastings: delta' from its conditional probability p1 (quadrature),
## psi' from its exact posterior if delta' = 0 (logit of a beta variable) or
## from a bivariate t_5 around the mode if delta' = 1; prior P(delta_k = 1) = 1/2
upd_mech <- function(st, z, M, des, gh) {
  s  <- sum(M); n <- length(M)
  mb <- mech_bf(z, M, des, gh, st$mode)
  p1 <- min(max(plogis(mb$logB), 1e-12), 1 - 1e-12)
  lw <- function(d, psi) if (d == 0) lbeta(s, n - s) - log(1 - p1) else
    loglik_logit(rbind(psi), z, M) + log_ip_logit(rbind(psi), des) - log(p1) -
      ldt(psi, mb$psi, mb$Lc, 5)
  d_new   <- rbinom(1, 1, p1)
  psi_new <- if (d_new == 0) c(qlogis(rbeta(1, s, n - s)), 0) else
    mb$psi + drop(mb$Lc %*% rnorm(2)) / sqrt(rchisq(1, 5) / 5)
  if (log(runif(1)) < lw(d_new, psi_new) - lw(st$delta, st$psi)) {
    st$delta <- d_new; st$psi <- psi_new
  }
  st$mode <- mb$psi; st$p1 <- p1
  st
}

## ---- intrinsic prior of the response model (Remark bpform, Corollary 9) ------
## beta_gamma | sigma^2 ~ N(0, c sigma^2 Sigma'_gg^{-1}), c = (1 + C^2) / (2 w),
## C standard Cauchy, w ~ Exp(1). Log Bayes factors of the K0 components for the
## columns s, with R = chol(Sigma'_gg), A = X'X and b = X'y (centred data)
logBI_comp <- function(A, b, S0, n, s, R, cvec) {
  Ri <- backsolve(R, diag(length(s)))
  e  <- eigen(crossprod(Ri, A[s, s, drop = FALSE] %*% Ri), symmetric = TRUE)
  bt <- drop(crossprod(e$vectors, crossprod(Ri, b[s])))
  -0.5 * rowSums(log1p(outer(cvec, e$values))) +
    (n - 1) / 2 * (log(S0) - log(S0 - colSums(bt^2 / outer(e$values, 1 / cvec, "+"))))
}

## posterior model probabilities given complete (y, X): list(w, lc)
resp_post <- function(y, X, G, pr, lprior) {
  n <- length(y); Xc <- ctr(X); yc <- y - mean(y); S0 <- sum(yc^2)
  A <- crossprod(Xc); b <- drop(crossprod(Xc, yc))
  lc <- lapply(seq_len(nrow(G)), function(k) {
    s <- which(G[k, ] == 1)
    if (length(s)) logBI_comp(A, b, S0, n, s, pr$Rg[[k]], pr$cvec) else 0
  })
  lB <- sapply(lc, logmeanexp) + lprior
  w  <- exp(lB - max(lB))
  list(w = w / sum(w), lc = lc, A = A, b = b, S0 = S0)
}

## exact draw of (gamma, component, beta_0, beta, sigma^2) given (y, X), and the
## conditional inclusion probabilities (Rao-Blackwellisation)
upd_resp <- function(y, X, G, pr, lprior) {
  n <- length(y); rp <- resp_post(y, X, G, pr, lprior)
  k <- sample.int(nrow(G), 1, prob = rp$w); s <- which(G[k, ] == 1)
  beta <- numeric(ncol(X)); rate <- rp$S0 / 2
  if (length(s)) {
    r  <- sample.int(length(pr$cvec), 1, prob = exp(rp$lc[[k]] - max(rp$lc[[k]])))
    P  <- rp$A[s, s, drop = FALSE] + crossprod(pr$Rg[[k]]) / pr$cvec[r]
    bh <- solve(P, rp$b[s]); rate <- (rp$S0 - sum(rp$b[s] * bh)) / 2
  }
  s2 <- 1 / rgamma(1, (n - 1) / 2, rate)
  if (length(s)) beta[s] <- bh + backsolve(chol(P / s2), rnorm(length(s)))
  list(beta0 = rnorm(1, mean(y) - sum(colMeans(X) * beta), sqrt(s2 / n)),
       beta = beta, sigma2 = s2, pip = drop(crossprod(G, rp$w)))
}

## ---- covariate model and missing values ------------------------------------
## nu | X under |Sigma|^{-(p+1)/2} (Appendix B.6)
upd_nu <- function(X) {
  n <- nrow(X); xbar <- colMeans(X)
  Sigma <- solve(stats::rWishart(1, n - 1, solve(crossprod(sweep(X, 2, xbar))))[, , 1])
  list(mu = xbar + drop(crossprod(chol(Sigma / n), rnorm(ncol(X)))), Sigma = Sigma)
}

## X_mis | rest, one missingness pattern at a time: independence Metropolis-
## Hastings with proposal the normal full conditional given the covariate and
## response models, accepted with the ratio of the logistic factors
## expit(psi_0k + zeta_k z_ik) of the missing entries with delta_k = 1
upd_xmis <- function(X, rows, M, y, nu, resp, mech, pr) {
  for (i in rows) {
    u  <- M[i[1], ]; o <- !u; ni <- length(i); ku <- which(u)
    B  <- solve(nu$Sigma[o, o, drop = FALSE], nu$Sigma[o, u, drop = FALSE])
    Si <- solve(nu$Sigma[u, u, drop = FALSE] - nu$Sigma[u, o, drop = FALSE] %*% B)
    m  <- sweep(sweep(X[i, o, drop = FALSE], 2, nu$mu[o]) %*% B, 2, nu$mu[u], "+")
    bu <- resp$beta[u]
    r  <- y[i] - resp$beta0 - drop(X[i, o, drop = FALSE] %*% resp$beta[o])
    V  <- solve(Si + tcrossprod(bu) / resp$sigma2)
    Xn <- (m %*% Si + outer(r, bu) / resp$sigma2) %*% V +
          matrix(rnorm(ni * length(ku)), ni) %*% chol(V)
    la <- numeric(ni)
    for (j in seq_along(ku)) {
      k <- ku[j]
      if (mech$delta[k] == 1) la <- la +
        plogis(mech$psi0[k] + mech$zeta[k] * (Xn[, j] - pr$m[k]) / pr$s[k], log.p = TRUE) -
        plogis(mech$psi0[k] + mech$zeta[k] * (X[i, k] - pr$m[k]) / pr$s[k], log.p = TRUE)
    }
    acc <- log(runif(ni)) < la
    X[i[acc], u] <- Xn[acc, , drop = FALSE]
  }
  X
}

## ---- Algorithm 2 ---------------------------------------------------------------
## Fixed intrinsic priors (line 1 of Algorithm 2). Sigma' and the standardisation
## of the mechanism use the posterior mean of nu given X_obs (with n = 178 the
## posterior of nu is concentrated); K0 scales c of the response prior and K0m
## imaginary designs of the mechanism prior are drawn once.
make_prior <- function(X, G, K0 = 1000, K0m = 100, ngh = 12, J = 200) {
  if (anyNA(X)) {
    dr  <- impute_da(X, J, prior = "IW")
    Sig <- Reduce(`+`, lapply(dr, `[[`, "Sigma")) / J
    mu  <- colMeans(Reduce(`+`, lapply(dr, `[[`, "X")) / J)
  } else {                                     # complete data: closed form
    mu  <- colMeans(X)
    Sig <- crossprod(sweep(X, 2, mu)) / (nrow(X) - ncol(X) - 2)
  }
  list(Rg   = lapply(seq_len(nrow(G)), function(k) {
                s <- which(G[k, ] == 1); if (length(s)) chol(Sig[s, s, drop = FALSE]) }),
       cvec = (1 + rcauchy(K0)^2) / (2 * rexp(K0)),
       des  = ip_logit_designs(K0m), gh = gh_rule(ngh),
       m = mu, s = sqrt(diag(Sig)))
}

## inclusion probabilities and model-averaged posterior mean of beta with the
## intrinsic prior, for complete data (oracle of Algorithm 2)
oracle_ip <- function(y, X, G, pr, model_prior = "SB") {
  lprior <- if (model_prior == "SB") -lchoose(ncol(G), rowSums(G)) else rep(0, nrow(G))
  rp <- resp_post(y, X, G, pr, lprior); beta <- numeric(ncol(X))
  for (k in which(rp$w > 1e-10)) {
    s <- which(G[k, ] == 1); if (!length(s)) next
    pw <- exp(rp$lc[[k]] - max(rp$lc[[k]])); pw <- pw / sum(pw)
    for (r in which(pw > 1e-8)) beta[s] <- beta[s] + rp$w[k] * pw[r] *
      drop(solve(rp$A[s, s, drop = FALSE] + crossprod(pr$Rg[[k]]) / pr$cvec[r], rp$b[s]))
  }
  list(pip = drop(crossprod(G, rp$w)), beta = setNames(beta, colnames(X)))
}

## Data-augmentation sampler of the selection model: Rao-Blackwellised inclusion
## probabilities of the response model, model-averaged posterior mean of beta,
## and probabilities that the mechanism of each incomplete column is MNAR.
## select_mech = FALSE fixes delta = 0, i.e. the same model and prior under an
## ignorable mechanism.
ibf_mnar <- function(y, X, G, pr, niter = 2000, burn = 500, select_mech = TRUE,
                     model_prior = "SB") {
  p <- ncol(X); Mx <- is.na(X); K <- which(colSums(Mx) > 0)
  inc  <- which(rowSums(Mx) > 0)
  rows <- split(inc, apply(Mx[inc, , drop = FALSE] * 1, 1, paste, collapse = ""))
  lprior <- if (model_prior == "SB") -lchoose(p, rowSums(G)) else rep(0, nrow(G))
  X    <- impute_da(X, 1, prior = "IW")[[1]]$X               # starting values (MAR)
  mech <- list(delta = integer(p), psi0 = numeric(p), zeta = numeric(p))
  st   <- lapply(seq_len(p), function(k)
    list(delta = 0, psi = c(qlogis(max(mean(Mx[, k]), 1e-3)), 0), mode = c(0, 0)))
  pip  <- numeric(p); pmnar <- numeric(p); bsum <- numeric(p)
  for (t in 1:niter) {
    nu   <- upd_nu(X)
    resp <- upd_resp(y, X, G, pr, lprior)
    if (select_mech) for (k in K) {
      st[[k]] <- upd_mech(st[[k]], (X[, k] - pr$m[k]) / pr$s[k], Mx[, k] * 1, pr$des, pr$gh)
      mech$delta[k] <- st[[k]]$delta; mech$psi0[k] <- st[[k]]$psi[1]
      mech$zeta[k]  <- st[[k]]$psi[2]
    }
    X <- upd_xmis(X, rows, Mx, y, nu, resp, mech, pr)
    if (t > burn) {
      pip <- pip + resp$pip; bsum <- bsum + resp$beta
      if (select_mech) pmnar[K] <- pmnar[K] + sapply(st[K], `[[`, "p1")
    }
  }
  list(pip   = setNames(pip / (niter - burn), colnames(X)),
       beta  = setNames(bsum / (niter - burn), colnames(X)),     # model averaged
       pmnar = setNames(pmnar / (niter - burn), colnames(X))[K])
}

## ---- one replicate ---------------------------------------------------------------
## MNAR missing values in x6, ..., x10; the methods of ozone_functions.R (which
## ignore the mechanism) and the IBF of the selection model; IBF_MAR is the same
## sampler with delta = 0 (it isolates the effect of modelling the mechanism)
one_rep_mnar <- function(dat, pmiss, zeta, G, J, L, oracle, niter = 2000, burn = 500,
                         prior_nu = "CE", model_prior = "SB", ablation = TRUE) {
  d  <- make_mnar(dat, pmiss, zeta)
  out <- ignorable_methods(d, G, J, L, oracle, prior_nu, model_prior)
  y  <- d$y; X <- as.matrix(d[, -1])
  pr <- make_prior(X, G)
  fm <- ibf_mnar(y, X, G, pr, niter, burn, TRUE, model_prior)
  fa <- if (ablation) ibf_mnar(y, X, G, pr, niter, burn, FALSE, model_prior) else
    list(pip = NA, beta = NA)
  out$pip   <- rbind(out$pip, oracle_IP = oracle$IP$pip, IBF_MAR = fa$pip, IBF_MNAR = fm$pip)
  out$beta  <- rbind(IBF_MAR = fa$beta, IBF_MNAR = fm$beta)
  out$pmnar <- fm$pmnar
  out
}
