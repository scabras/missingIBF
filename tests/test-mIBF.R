## Basic checks of mIBF (run by R CMD check)
library(missingIBF)
set.seed(1)
n <- 60
X <- matrix(rnorm(n * 3), n, dimnames = list(NULL, c("x1", "x2", "x3")))
y <- 1 + 2 * X[, 1] + rnorm(n)
X[sample(n, 10), 2] <- NA
d <- data.frame(y, X)

fit <- mIBF(y ~ x1 + x2 + x3, data = d, J = 5, L = 5, verbose = FALSE)
stopifnot(nrow(fit$models) == 8,
          abs(sum(fit$PostProb) - 1) < 1e-8,
          fit$logBF[[1]] == 0,
          all(fit$inclprob >= 0 & fit$inclprob <= 1),
          fit$MPM[["x1"]] == 1,
          nrow(fit$top) == 8)

fit2 <- mIBF(y ~ x1 + x2 + x3, data = d, models = list("x1", c("x1", "x2")),
             prior.models = "ScottBerger", J = 5, L = 5, verbose = FALSE)
stopifnot(nrow(fit2$models) == 3, abs(sum(fit2$PostProb) - 1) < 1e-8)

## complete data: the arithmetic IBF of the complete data
fit3 <- mIBF(y ~ x1 + x3, data = data.frame(y, X[, c(1, 3)]), L = 5, verbose = FALSE)
stopifnot(fit3$J == 1, fit3$n.incomplete == 0)
