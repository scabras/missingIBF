## =====================================================================
## example4_run.R  --  generation of the results (no plots here)
## Paper: Example 4 (Section 5.6, Table 3) and Figure 3.
## The four data sets of Table 3 (n = 200; scenarios (beta1, phi1) in
## {0, 1} x {0, 3}) are in data/; x is NA on the rows with M = 1.
## Each data set is analysed twice with independent random numbers.
## Run from this folder; a few minutes per analysis.
## Output: results/ex4_logbf.rds, results/ip_draws.rds
## =====================================================================
source("example4_functions.R")
set.seed(2026)
dir.create("results", showWarnings = FALSE)

scen <- c("beta0_phi0", "beta1_phi0", "beta0_phi3", "beta1_phi3")
res <- lapply(scen, function(s) {
  d <- read.csv(file.path("data", paste0("example4_", s, ".csv")))
  runs <- t(replicate(2, analyse_ex4(d$y, d$x, d$M)))      # 2 x 4 log Bayes factors
  print(round(runs, 2))
  list(scenario = s, m = sum(d$M), logB = runs)
})
saveRDS(res, "results/ex4_logbf.rds")

## 10^5 exact draws from the standardised intrinsic prior of the mechanism (Figure 3)
saveRDS(rip_logit(1e5), "results/ip_draws.rds")
