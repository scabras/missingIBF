## =====================================================================
## ozone_run.R  --  generation of the results (no plots here)
## Paper: Section 6.2 and Appendix G. Run from this folder; requires the
## packages BayesVarSel (data) and mice (ampute); a few hours on a multicore computer.
## Experiment 2 of BA (Garcia-Donato et al., 2025, Section 6.2): MAR missing values in x6, ..., x10, with 10, 20 or
## 30% of missing values per variable and 1000 replicates per level.
## Methods: g-BF (BA), IBF (this paper), FBF (Mulder's discussion of BA).
## Output: results/ozone_oracle.rds and results/ozone_XX.rds (XX = 10, 20, 30)
## =====================================================================
source("ozone_functions.R")
library(parallel)                      # mclapply; on Windows set cores <- 1
RNGkind("L'Ecuyer-CMRG"); set.seed(2025)

dat   <- load_ozone()
G     <- model_space(names(dat)[-1])   # 2^7 = 128 models
pmiss <- c(0.10, 0.20, 0.30)           # proportion of missing values per variable
R     <- 1000                          # replicates per level, as in BA
J     <- 50                            # imputations
L     <- 50                            # training samples per model
cores <- max(1, detectCores() - 1)
dir.create("results", showWarnings = FALSE)

## full-data references: they do not change across replicates
oracle <- oracle_pips(dat, G, L = 500)
saveRDS(oracle, "results/ozone_oracle.rds")

## one replicate first, to check the settings and the running time
t1 <- system.time(chk <- one_rep(dat, 0.30, G, J, L, oracle))[["elapsed"]]
print(round(chk$pip, 3)); print(round(chk$miss, 3)); print(chk$acceptance)
cat(sprintf("Expected running time: %.1f hours on %d cores\n",
            t1 * R * length(pmiss) / cores / 3600, cores))

for (q in pmiss) {
  mc.reset.stream()
  res <- mclapply(1:R, function(r) one_rep(dat, q, G, J, L, oracle), mc.cores = cores)
  saveRDS(res, sprintf("results/ozone_%02d.rds", round(100 * q)))
}
