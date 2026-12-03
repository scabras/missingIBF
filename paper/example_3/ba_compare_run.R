## =====================================================================
## ba_compare_run.R  --  generation of the results (no plots here)
## Paper: Example 3 (Section 3.4), comparison with the imputed g'-prior.
## n = 10, two covariates, x1 missing in rows 3 and 8 (Table 1).
## Run from this folder; a few minutes.
## Output: results/ba_logbf.rds (per-draw log BFs), results/ba_prior.csv
## =====================================================================
source("ba_compare_functions.R")
set.seed(2025)

## data (generated once from y = 1 + 1.5 x1 + e, (x1,x2) bivariate normal, rho = 0.5)
y  <- c(2.18, 2.15, 2.17, 1.98, 1.68, -0.13, 0.66, 4.21, 0.32, 0.69)
x1 <- c(1.91, 1.03,   NA, 0.52, -0.75, -0.16, -0.75,  NA, -0.88, -0.05)
x2 <- c(1.94, -0.10, 2.50, 0.79, -0.46, 0.50, -0.15, 1.23, 2.05, 1.20)
X  <- cbind(x1, x2); miss <- which(is.na(x1)); n <- length(y)

J <- 5000; K <- 100
draws  <- da_draws(X, miss, J)
models <- list("x1" = 1, "x2" = 2, "x1+x2" = 1:2)
dir.create("results", showWarnings = FALSE)
res <- lapply(models, function(cols) bf_four_priors(y, draws, cols, K))
saveRDS(res, "results/ba_logbf.rds")

## prior densities of beta_1 (model {x1}, sigma = 1)
b   <- seq(-6, 6, length.out = 601)
s11 <- sapply(draws, function(d) d$Sigma[1, 1])
write.csv(data.frame(b = b, prior_beta1(b, s11, n)), "results/ba_prior.csv", row.names = FALSE)
