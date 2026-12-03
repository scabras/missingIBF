## =====================================================================
## mIBF: variable selection in the normal linear model with missing
## quantitative covariates, with the imputed intrinsic Bayes factor
## (arithmetic IBF of Algorithm 1 of the paper).
##
## For every model gamma and every completed design X^(j), j = 1, ..., J,
##   B^AI_{gamma0}(d^(j)) = B^N_{gamma0}(d^(j)) * (1/L) sum_l B^N_{0gamma}(d^(l,j)),
## where d^(l,j) is the l-th minimal training sample (p_gamma + 2 rows, drawn
## once from the rows with missing covariates, I_miss) of the j-th completed
## data set, and B^N is the Bayes factor with the default prior 1/sigma^2.
## The Bayes factor of gamma against the null model is the average over the
## imputations, B^AI_{gamma0} = (1/J) sum_j B^AI_{gamma0}(d^(j)) (Eq. aibf).
## Every model is compared with the null model (intercept only), so the
## posterior probabilities are coherent over the whole model space.
## =====================================================================

mIBF <- function(formula, data, models = NULL,
                 prior.models = c("Constant", "ScottBerger"),
                 n.keep = 10, J = 50, L = 50, burnin = 200, thin = 5,
                 seed = NULL, verbose = TRUE) {
  cl <- match.call()
  prior.models <- match.arg(prior.models)
  if (!is.null(seed)) set.seed(seed)
  if (J < 1 || L < 1 || n.keep < 1) stop("'J', 'L' and 'n.keep' must be positive")

  ## ---- response and covariates ---------------------------------------------
  mf <- stats::model.frame(formula, data, na.action = stats::na.pass)
  tt <- attr(mf, "terms")
  if (attr(tt, "intercept") == 0) stop("the models must contain the intercept")
  lab <- gsub("`", "", attr(tt, "term.labels"), fixed = TRUE)
  if (length(lab) == 0) stop("at least one covariate is needed")
  if (!identical(lab, names(mf)[-1]))
    stop("only main effects of quantitative covariates are allowed: create ",
         "interactions or other derived covariates as new columns of 'data'")
  isnum <- vapply(mf[-1], function(v) is.numeric(v) && is.null(dim(v)), logical(1))
  if (!all(isnum))
    stop("the covariates must be quantitative (numeric): ",
         paste(lab[!isnum], collapse = ", "))
  y <- stats::model.response(mf)
  if (!is.numeric(y) || !is.null(dim(y))) stop("the response must be a numeric vector")
  y <- as.numeric(y)
  X <- as.matrix(mf[-1]); storage.mode(X) <- "double"; colnames(X) <- lab
  ok <- !is.na(y)
  if (any(!ok)) {
    warning(sum(!ok), " rows with a missing response have been removed")
    y <- y[ok]; X <- X[ok, , drop = FALSE]
  }
  n <- length(y); p <- ncol(X)
  if (p > 20) stop("at most 20 covariates (2^20 models) are allowed")
  if (n < p + 3) stop("at least p + 3 rows with an observed response are needed")
  if (any(colSums(!is.na(X)) < 2))
    stop("covariates with fewer than two observed values: ",
         paste(lab[colSums(!is.na(X)) < 2], collapse = ", "))
  if (any(apply(X, 2, stats::var, na.rm = TRUE) == 0))
    stop("constant covariates are not allowed")

  ## ---- model space -------------------------------------------------------------
  G    <- model_matrix(models, lab)                 # null model in the first row
  K    <- nrow(G)
  idx  <- lapply(seq_len(K), function(k) which(G[k, ] == 1L))
  size <- lengths(idx)

  ## ---- rows that must be imputed and minimal training samples ------------------
  Imiss <- which(rowSums(is.na(X)) > 0); m <- length(Imiss)
  if (m == 0) {
    if (verbose) message("No missing covariates: the arithmetic IBF of the complete data is computed.")
    J <- 1; pool <- seq_len(n)
  } else pool <- Imiss
  if (verbose && as.numeric(K) * J * L > 5e6)
    message(sprintf("%d models x %d imputations x %d training samples: this may take long.",
                    K, J, L))
  ## L random orders of the rows, drawn once: the training sample of size b of
  ## the l-th set is made of its first b rows of I_miss, or of all rows when
  ## I_miss has fewer than b rows. The same rows are used for every imputation.
  perm_pool <- matrix(replicate(L, pool[sample.int(length(pool))]), ncol = L)
  perm_all  <- matrix(replicate(L, sample.int(n)), ncol = L)
  rows_l <- function(l, b)
    if (length(pool) >= b) perm_pool[seq_len(b), l] else perm_all[seq_len(b), l]

  ## ---- imputations X^(j) ---------------------------------------------------------
  Xs <- if (m == 0) list(X) else impute_da(X, J, burnin, thin)

  ## ---- arithmetic IBF of every model on every completed data set ---------------
  sizes <- sort(unique(size[size > 0]))
  logB  <- matrix(NA_real_, J, K)
  if (verbose) pb <- utils::txtProgressBar(min = 0, max = J, style = 3)
  for (j in seq_len(J)) {
    Xj   <- Xs[[j]]
    full <- log_mN(cross_prod(Xj, y), idx)              # log m^N_gamma(d^(j))
    corr <- matrix(NA_real_, L, K)                       # log B^N_{0 gamma}(d^(l,j))
    for (s in sizes) {
      b  <- s + 2; ks <- which(size == s)
      for (l in seq_len(L)) {
        r  <- rows_l(l, b)
        cp <- cross_prod(Xj[r, , drop = FALSE], y[r])
        corr[l, ks] <- log_mN(cp, list(integer(0))) - log_mN(cp, idx[ks])
      }
    }
    logB[j, ] <- full - full[1] + apply(corr, 2, logmeanexp)
    if (verbose) utils::setTxtProgressBar(pb, j)
  }
  if (verbose) close(pb)
  logB[, 1] <- 0
  logBF <- apply(logB, 2, logmeanexp)                  # average over the imputations
  if (anyNA(logBF))
    warning("no proper training sample for ", sum(is.na(logBF)), " models: ",
            "their posterior probability is set to 0")

  ## ---- posterior probabilities --------------------------------------------------
  lw <- logBF + log_prior_models(G, prior.models)
  w  <- exp(lw - max(lw, na.rm = TRUE)); w[is.na(w)] <- 0; w <- w / sum(w)
  labs <- model_labels(G)
  incl <- colSums(G * w)
  MPM  <- stats::setNames(as.integer(incl >= 0.5), lab)
  o    <- order(w, decreasing = TRUE)[seq_len(min(n.keep, K))]
  top  <- data.frame(G[o, , drop = FALSE], logBF = logBF[o], BF = exp(logBF[o]),
                     PostProb = w[o], row.names = labs[o], check.names = FALSE)

  res <- list(call = cl, variables = lab, n = n, p = p,
              n.incomplete = m, prop.missing = colMeans(is.na(X)),
              J = J, L = L, prior.models = prior.models,
              models = G, model.labels = labs,
              logBF = stats::setNames(logBF, labs), BF = stats::setNames(exp(logBF), labs),
              PostProb = stats::setNames(w, labs),
              inclprob = incl, HPM = stats::setNames(G[which.max(w), ], lab), MPM = MPM,
              MPM.in.models = any(apply(G, 1, function(g) all(g == MPM))),
              top = top)
  class(res) <- "mIBF"
  res
}

## ---- methods ---------------------------------------------------------------------

print.mIBF <- function(x, digits = 3, ...) {
  cat("\nCall:\n"); print(x$call)
  cat("\nImputed intrinsic Bayes factors (arithmetic IBF, Algorithm 1)\n")
  cat(sprintf("Rows: %d; covariates: %d; rows with missing covariates: %d\n",
              x$n, x$p, x$n.incomplete))
  cat(sprintf("Imputations J = %d; training samples per model L = %d; prior on the models: %s\n",
              x$J, x$L, x$prior.models))
  cat(sprintf("\nThe %d most probable of the %d models (Bayes factors against the null model):\n",
              nrow(x$top), nrow(x$models)))
  ind  <- as.matrix(x$top[, x$variables, drop = FALSE])
  show <- data.frame(ifelse(ind == 1, "*", ""), BF = format(x$top$BF, digits = digits),
                     PostProb = round(x$top$PostProb, digits), check.names = FALSE)
  print(show, row.names = FALSE)
  cat("\nPosterior inclusion probabilities:\n")
  print(round(x$inclprob, digits))
  cat("\nMedian probability model:",
      if (any(x$MPM == 1)) paste(x$variables[x$MPM == 1], collapse = " + ") else "Null model",
      if (!x$MPM.in.models) "(not in the model space)" else "", "\n")
  invisible(x)
}

summary.mIBF <- function(object, ...) {
  tab <- data.frame(Incl.prob = object$inclprob,
                    HPM = ifelse(object$HPM == 1, "*", ""),
                    MPM = ifelse(object$MPM == 1, "*", ""),
                    row.names = object$variables)
  structure(list(call = object$call, table = tab, prior.models = object$prior.models),
            class = "summary.mIBF")
}

print.summary.mIBF <- function(x, digits = 3, ...) {
  cat("\nCall:\n"); print(x$call)
  cat("\nInclusion probabilities, highest posterior model (HPM) and median probability model (MPM):\n")
  tab <- x$table; tab$Incl.prob <- round(tab$Incl.prob, digits)
  print(tab)
  cat("\nPrior on the model space:", x$prior.models, "\n")
  invisible(x)
}
