## =====================================================================
## ibf_examples_run.R  --  generation of the results (no plots here)
## Paper: numerical checks of Examples 1 and 2 (Sections 2.6 and 3.3,
## Appendices A.7 and C.7): 100 simulated data sets for each example.
## Run from this folder; about 15 minutes.
## Output: results/ex1.csv, results/ex2.csv
## =====================================================================
source("ibf_examples_functions.R")
set.seed(2026)

nsim <- 100      # data sets per example
n    <- 50       # sample size
m    <- 15       # |I_miss|, missing completely at random
J1   <- 2000     # imputations, Example 1 (harmonic mean needs more draws)
J    <- 400      # imputations, Example 2
K    <- 400      # inner Monte Carlo draws (Example 2; L in Eq. (eiibf))
eff  <- rep(c(0, 0.2, 0.4, 0.6), length.out = nsim)   # mu (Ex. 1), beta1 (Ex. 2)
dir.create("results", showWarnings = FALSE)

## Example 1 ------------------------------------------------------------
res1 <- t(sapply(1:nsim, function(s) {
  x    <- rnorm(n, eff[s], 1)
  miss <- sample.int(n, m)
  x0   <- x[-miss]
  c(mu = eff[s], ibf_alg1_ex1(x0, m, J1), B_I = logBI_ex1(x0))
}))
write.csv(res1, "results/ex1.csv", row.names = FALSE)

## Example 2 ------------------------------------------------------------
res2 <- t(sapply(1:nsim, function(s) {
  x    <- rnorm(n)
  y    <- 1 + eff[s] * x + rnorm(n)
  miss <- sample.int(n, m)
  c(beta1 = eff[s], bf_ex2(y, x, miss, J, K))
}))
write.csv(res2, "results/ex2.csv", row.names = FALSE)
