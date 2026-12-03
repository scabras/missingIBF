## =====================================================================
## ozone_functions.R
## Experiment 2 (Ozone data) of Garcia-Donato et al. (2025, Bayesian
## Analysis 20, 1677-1778, Section 6.2; "BA" below), extended with the
## imputed intrinsic Bayes factor (IBF) of the paper and with the imputed
## fractional Bayes factor (FBF) of Mulder's discussion of BA (pp. 1722-1724).
## Notation as in the paper: p covariates; a model gamma (a 0/1 row of G)
## has p_gamma covariates; nu = (mu, Sigma) is the imputation parameter;
## J imputations; L training samples per model; I_miss = rows with at
## least one missing covariate. Packages: mice (ampute), BayesVarSel (data).
## =====================================================================

logmeanexp <- function(v) { mx <- max(v); mx + log(mean(exp(v - mx))) }

## ---- data and model space -------------------------------------------
## y and the seven main effects x4, ..., x10 of Ozone35 (n = 178), as in BA
load_ozone <- function() {
  e <- new.env(); utils::data("Ozone35", package = "BayesVarSel", envir = e)
  v <- c("y", paste0("x", 4:10))
  stopifnot(all(v %in% names(e$Ozone35)))
  e$Ozone35[, v]
}

## the 2^p models as rows of a 0/1 matrix G (null model first)
model_space <- function(vars) {
  G <- as.matrix(expand.grid(rep(list(0:1), length(vars))))
  G <- G[order(rowSums(G)), , drop = FALSE]
  dimnames(G) <- list(NULL, vars)
  G
}

## posterior inclusion probabilities from the log B_{gamma 0}; model prior
## "SB": p(gamma) proportional to 1 / choose(p, p_gamma), or "uniform"
pip <- function(logB, G, model_prior = "SB") {
  lw <- logB - (if (model_prior == "SB") lchoose(ncol(G), rowSums(G)) else 0)
  w  <- exp(lw - max(lw))
  drop(crossprod(G, w / sum(w)))
}

## ---- missing data -----------------------------------------------------
## MAR amputation (mice::ampute) of each variable in 'vars' on a proportion
## 'pmiss' of the rows. The probability that a value is missing depends on
## the always-observed variables 'drivers'; drivers = NULL uses the ampute
## default weights (all the other variables of the full data).
make_missing <- function(dat, pmiss, vars = paste0("x", 6:10),
                         drivers = c("y", "x4", "x5"), type = "RIGHT") {
  out <- dat
  for (v in vars) {
    pat <- matrix(1, 1, ncol(dat), dimnames = list(NULL, names(dat)))
    pat[1, v] <- 0
    w <- NULL
    if (!is.null(drivers)) { w <- 0 * pat; w[1, drivers] <- 1 }
    a <- mice::ampute(dat, prop = pmiss, patterns = pat, mech = "MAR",
                      weights = w, type = type)
    out[is.na(a$amp[[v]]), v] <- NA
  }
  out
}

## ---- imputation: data augmentation for (nu, X_mis) ---------------------
## x_i | nu ~ N_p(mu, Sigma). prior = "CE": reference prior of Chang and
## Eaves (1990), |Sigma|^{-(p+1)/2} |I + Sigma o Sigma^{-1}|^{-1/2} (o is the
## Hadamard product), as in BA. The P-step proposes from the posterior under
## |Sigma|^{-(p+1)/2} and accepts with probability
## 2^{p/2} |I + Sigma o Sigma^{-1}|^{-1/2} <= 1 (Sun and Berger, 2006).
## prior = "IW": |Sigma|^{-(p+1)/2} (Appendix B.6 of the paper).
## Each incomplete row must have at least one observed covariate.
## Returns J draws list(X = X^(j), Sigma = Sigma^(j)); attribute "acceptance".
impute_da <- function(X, J, burn = 200, thin = 5, prior = c("CE", "IW")) {
  prior <- match.arg(prior)
  n <- nrow(X); p <- ncol(X); M <- is.na(X)
  for (k in 1:p) X[M[, k], k] <- mean(X[!M[, k], k])          # starting values
  inc  <- which(rowSums(M) > 0)
  rows <- split(inc, apply(M[inc, , drop = FALSE] * 1, 1, paste, collapse = ""))
  draws <- vector("list", J); nprop <- 0
  for (it in 1:(burn + J * thin)) {
    ## P-step: Sigma | X ~ IW(S, n - 1) (accept-reject for CE), mu | Sigma, X
    xbar <- colMeans(X); Sinv <- solve(crossprod(sweep(X, 2, xbar)))
    repeat {
      Sigma <- solve(stats::rWishart(1, n - 1, Sinv)[, , 1]); nprop <- nprop + 1
      if (nprop > 1e3 * it) stop("acceptance of the CE step too low: use prior = \"IW\"")
      if (prior == "IW" || log(runif(1)) < p / 2 * log(2) -
          0.5 * determinant(diag(p) + Sigma * solve(Sigma))$modulus[1]) break
    }
    mu <- xbar + drop(crossprod(chol(Sigma / n), rnorm(p)))
    ## I-step: x_mis | x_obs, nu, one missingness pattern at a time
    for (i in rows) {
      u  <- M[i[1], ]; o <- !u
      B  <- solve(Sigma[o, o, drop = FALSE], Sigma[o, u, drop = FALSE])
      cm <- sweep(sweep(X[i, o, drop = FALSE], 2, mu[o]) %*% B, 2, mu[u], "+")
      cv <- Sigma[u, u, drop = FALSE] - Sigma[u, o, drop = FALSE] %*% B
      X[i, u] <- cm + matrix(rnorm(length(i) * sum(u)), length(i)) %*% chol(cv)
    }
    if (it > burn && (it - burn) %% thin == 0)
      draws[[(it - burn) / thin]] <- list(X = X, Sigma = Sigma)
  }
  structure(draws, acceptance = (burn + J * thin) / nprop)
}

## ---- Bayes factors for a complete sample (y, X_gamma) -------------------
ctr <- function(Xg) Xg - rep(colMeans(Xg), each = nrow(Xg))      # centring

## log m^N_gamma with the default prior 1/sigma^2 for (beta_0, beta_gamma,
## sigma^2); NA if the centred design is rank deficient
logmN <- function(y, Xg) {
  n <- length(y); pg <- ncol(Xg); k <- n - pg - 1; yc <- y - mean(y)
  ld <- 0; rss <- sum(yc^2)
  if (pg > 0) {
    q <- qr(ctr(Xg)); if (q$rank < pg) return(NA_real_)
    ld <- 2 * sum(log(abs(diag(q$qr)))); rss <- sum(qr.resid(q, yc)^2)
  }
  lgamma(k / 2) - k / 2 * log(pi) - 0.5 * log(n) - 0.5 * ld - k / 2 * log(rss)
}

## Zellner g-prior, Eq. (22) of BA (oracle and listwise deletion g-BF: g = n)
logBg <- function(y, Xg, g) {
  n <- length(y); pg <- ncol(Xg); yc <- y - mean(y); S0 <- sum(yc^2)
  rss <- if (pg == 0) S0 else sum(qr.resid(qr(ctr(Xg)), yc)^2)
  (n - pg - 1) / 2 * log1p(g) - (n - 1) / 2 * log1p(g * rss / S0)
}

## imputation g'-prior beta_gamma | sigma, nu ~ N(0, g' sigma^2 Sigma_gg^{-1}):
## log Bayes factor for one draw (X^(j), Sigma^(j)); its average over the draws
## is the imputed g'-BF, Eq. (24) of BA, which uses g' = 1
logBgprime <- function(y, Xg, Sgg, gprime = 1) {
  if (ncol(Xg) == 0) return(0)
  n <- length(y); yc <- y - mean(y); Xc <- ctr(Xg); S0 <- sum(yc^2)
  A <- crossprod(Xc); b <- crossprod(Xc, yc)
  -0.5 * determinant(diag(ncol(Xg)) + gprime * solve(Sgg, A))$modulus[1] +
    (n - 1) / 2 * (log(S0) - log(S0 - drop(crossprod(b, solve(A + Sgg / gprime, b)))))
}

## ---- imputed IBF (Algorithm 1 of the paper) ------------------------------
## L training samples of size p_gamma + 2 for every model, drawn once from
## 'rows' (from all rows if fewer than p_gamma + 2 are available), with the
## log default marginals of the null model on them (they do not depend on X)
train_sets <- function(y, rows, G, L) {
  lapply(seq_len(nrow(G)), function(k) {
    b <- sum(G[k, ]) + 2
    r <- if (length(rows) >= b) rows else seq_along(y)
    I <- t(replicate(L, r[sample.int(length(r), b)]))
    list(I = I, lm0 = apply(I, 1, function(i) logmN(y[i], matrix(0, b, 0))))
  })
}

## log B^{AI}_{gamma 0}(d^(j)) of Eq. (aibf) for all models:
## log B^N_{gamma 0}(d^(j)) + log mean_l B^N_{0 gamma}(d^(l,j))
logIBF <- function(y, X, G, tr) {
  m0 <- logmN(y, X[, 0, drop = FALSE])
  sapply(seq_len(nrow(G)), function(k) {
    g <- which(G[k, ] == 1)
    if (length(g) == 0) return(0)
    lc <- tr[[k]]$lm0 - apply(tr[[k]]$I, 1, function(i) logmN(y[i], X[i, g, drop = FALSE]))
    logmN(y, X[, g, drop = FALSE]) - m0 + logmeanexp(lc[is.finite(lc)])
  })
}

## ---- fractional Bayes factor (O'Hagan, 1995) as in Mulder's discussion ----
## log density at 0 of a q-variate Student-t with location m, scale Lam, nu d.f.
ldt0 <- function(m, Lam, nu) {
  q <- length(m)
  lgamma((nu + q) / 2) - lgamma(nu / 2) - q / 2 * log(nu * pi) -
    0.5 * determinant(Lam)$modulus[1] -
    (nu + q) / 2 * log1p(drop(crossprod(m, solve(Lam, m))) / nu)
}

## Savage-Dickey form of the FBF of each model against the full model: the
## posterior (post) and the fractional posterior with fraction b (frac) of the
## full model, both Student-t under the default prior 1/sigma^2, evaluated at
## beta_{-gamma} = 0; log B^F_{gamma, full} = post - frac. adjusted = TRUE
## centres the fractional prior at 0 (Mulder, 2014). Returns a 2 x 2^p matrix.
fbf_sd <- function(y, X, G, b, adjusted = FALSE) {
  n <- length(y); p <- ncol(X); Xc <- ctr(X); yc <- y - mean(y)
  A <- crossprod(Xc); bh <- solve(A, crossprod(Xc, yc)); Ai <- solve(A)
  rss <- sum((yc - Xc %*% bh)^2); nu1 <- n - p - 1; nub <- n * b - p - 1
  sapply(seq_len(nrow(G)), function(k) {
    s <- G[k, ] == 0
    if (!any(s)) return(c(post = 0, frac = 0))                  # full model
    c(post = ldt0(bh[s], rss / nu1 * Ai[s, s, drop = FALSE], nu1),
      frac = ldt0(bh[s] * !adjusted, rss / nub * Ai[s, s, drop = FALSE], nub))
  })
}

## log B^F_{gamma 0} from the output of fbf_sd (row "post" and row "frac")
logFBF <- function(m) { l <- m["post", ] - m["frac", ]; l - l[1] }

## ---- full-data references (oracles) ------------------------------------
## minimal fraction of the full model: b = (p + 2) / n
oracle_pips <- function(dat, G, L = 500, model_prior = "SB", adjusted = FALSE) {
  y <- dat$y; X <- as.matrix(dat[, -1]); n <- length(y)
  list(g   = pip(apply(G, 1, function(gam) logBg(y, X[, gam == 1, drop = FALSE], n)),
                 G, model_prior),
       IBF = pip(logIBF(y, X, G, train_sets(y, seq_len(n), G, L)), G, model_prior),
       FBF = pip(logFBF(fbf_sd(y, X, G, (ncol(X) + 2) / n, adjusted)), G, model_prior))
}

## ---- one replicate --------------------------------------------------------
## Inclusion probabilities of: the oracles (full data, given in 'oracle');
## listwise deletion g-BF (g = number of complete rows), IBF and FBF; imputed
## g'-BF (BA, g' = 1) and imputed IBF, with the same imputations from the
## covariate model; imputed FBF as in Mulder's discussion: imputations from the
## predictive distribution of the full model (joint normal model of y and the
## covariates), and averages over them of the posterior and of the fractional
## posterior densities at beta_{-gamma} = 0, with b = (p + 2) / n. The prior of
## the joint normal model is 'prior_full' ("CE" or "IW").
one_rep <- function(dat, pmiss, G, J, L, oracle, prior_nu = "CE",
                    model_prior = "SB", drivers = c("y", "x4", "x5"),
                    adjusted = FALSE, prior_full = prior_nu) {
  ignorable_methods(make_missing(dat, pmiss, drivers = drivers), G, J, L, oracle,
                    prior_nu, model_prior, adjusted, prior_full)
}

## the methods above for a data set d with missing values (also used in the
## MNAR study, ozone_mnar_functions.R)
ignorable_methods <- function(d, G, J, L, oracle, prior_nu = "CE", model_prior = "SB",
                              adjusted = FALSE, prior_full = prior_nu) {
  y <- d$y; X <- as.matrix(d[, -1]); n <- length(y)
  Imiss <- which(rowSums(is.na(X)) > 0); cc <- setdiff(seq_len(n), Imiss)
  ## listwise deletion
  lg_ld <- apply(G, 1, function(gam)
    logBg(y[cc], X[cc, gam == 1, drop = FALSE], length(cc)))
  lI_ld <- logIBF(y[cc], X[cc, , drop = FALSE], G,
                  train_sets(y[cc], seq_along(cc), G, L))
  lF_ld <- logFBF(fbf_sd(y[cc], X[cc, , drop = FALSE], G, (ncol(X) + 2) / length(cc),
                         adjusted))
  ## imputation; training rows drawn once from I_miss
  dr <- impute_da(X, J, prior = prior_nu)
  tr <- train_sets(y, Imiss, G, L)
  lgp <- lI <- matrix(NA, J, nrow(G))
  for (j in 1:J) {
    Xj <- dr[[j]]$X; Sj <- dr[[j]]$Sigma
    lgp[j, ] <- apply(G, 1, function(gam) {
      s <- gam == 1; logBgprime(y, Xj[, s, drop = FALSE], Sj[s, s, drop = FALSE]) })
    lI[j, ] <- logIBF(y, Xj, G, tr)
  }
  ## imputed FBF (Mulder): imputations under the full model
  drF <- impute_da(cbind(y = y, X), J, prior = prior_full)
  sdF <- lapply(drF, function(z) fbf_sd(y, z$X[, -1], G, (ncol(X) + 2) / n, adjusted))
  lF  <- apply(sapply(sdF, function(m) m["post", ]), 1, logmeanexp) -
         apply(sapply(sdF, function(m) m["frac", ]), 1, logmeanexp)
  list(pip = rbind(oracle_g   = oracle$g,
                   oracle_IBF = oracle$IBF,
                   oracle_FBF = oracle$FBF,
                   LD_g       = pip(lg_ld, G, model_prior),
                   LD_IBF     = pip(lI_ld, G, model_prior),
                   LD_FBF     = pip(lF_ld, G, model_prior),
                   imp_gprime = pip(apply(lgp, 2, logmeanexp), G, model_prior),
                   imp_IBF    = pip(apply(lI, 2, logmeanexp), G, model_prior),
                   imp_FBF    = pip(lF - lF[1], G, model_prior)),
       miss = c(incomplete = length(Imiss) / n, colMeans(is.na(X))),
       acceptance = c(cov = attr(dr, "acceptance"), full = attr(drF, "acceptance")))
}
