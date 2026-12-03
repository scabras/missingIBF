# Reproducing the results of the paper

Cabras, S. (2026). *Objective Bayesian model selection with missing data via
intrinsic Bayes factors*.

Each folder contains the code of one example or simulation study, with the
generation of the results separated from their analysis:

* `*_functions.R` – functions, with the notation of the paper;
* `*_run.R` (or `Simulation-*.R`) – generates the results and saves them in `results/`;
* `*_analysis.R` (or `Analysis-*.R`) – reads `results/` and writes the tables
  (`results/*.tex`) and the figures (`images/*.pdf`).

**Every script must be run with its folder as working directory**, for example
`cd paper/ozone && Rscript ozone_run.R`, or in RStudio after
`setwd()` to the folder. The random seeds are set in the run scripts.

## Requirements

R (≥ 4.1) and the packages `ggplot2` (figures of the simulation studies),
`mice` (function `ampute`) and `BayesVarSel` (Ozone data). The parallel runs
use `parallel::mclapply` (on Windows set `cores <- 1`) and
`parallel::makeCluster`.

```r
install.packages(c("ggplot2", "mice", "BayesVarSel"))
```

## Contents

| Paper | Folder | Run | Analysis | Output |
|---|---|---|---|---|
| Examples 1 and 2: numerical checks (Sections 2.6, 3.3; Appendices A.7, C.7) | `examples_1_2/` | `ibf_examples_run.R` | `ibf_examples_analysis.R` | Figure 1 (`images/bf_check_examples.pdf`) |
| Example 3: comparison with the imputed *g′*-prior (Section 3.4) | `example_3/` | `ba_compare_run.R` | `ba_compare_analysis.R` | Table 2 (`results/ba_table.tex`), Figure 2 (`images/ba_priors.pdf`) |
| Example 4: MNAR, one covariate (Section 5.6) and intrinsic prior of the logistic mechanism | `example_4/` | `example4_run.R` | `example4_analysis.R` | Table 3 (`results/ex4_table.tex`), Figure 3 (`images/ip_logit.pdf`) |
| Five covariates: imputed IBF vs imputed *g′*-prior (Section 6.1, Appendix F) | `simulation_five_covariates/` | `Simulation-IBF-Conventional.R` | `Analysis-IBF-Conventional.R` | Table 4 (`results/sim-ibf-scenarios.tex`), Figures 4–6 (`results/plots/FPP.pdf`, `FNP.pdf`, `MSE.pdf`), Table 5 (`results/sim-ibf-levels.tex`), Table 6 (`results/sim-ibf-signif.tex`) |
| Ozone data, missing at random (Section 6.2, Appendix G) | `ozone/` | `ozone_run.R` | `ozone_analysis.R` | Table 7 (`results/ozone_oracle_table.tex`), Table 8 (`results/ozone_table.tex`), Figure 7 (`images/ozone_pip.pdf`) |
| Ozone data, missing not at random (Section 6.3, Appendix H) | `ozone/` | `ozone_mnar_run.R` | `ozone_mnar_analysis.R` | Table 9 (`results/mnar_oracle_table.tex`), Table 10 (`results/mnar_table.tex`), Figures 8–10 (`images/mnar_pip_z0.pdf`, `mnar_pmnar.pdf`, `mnar_beta.pdf`) |

## Notes

* **Examples 1 and 2** (`examples_1_2/`): 100 simulated data sets per example;
  the imputed IBF of Algorithm 1 is compared with the Bayes factor of its
  intrinsic prior.
* **Example 3** (`example_3/`): the data of Table 1 are in `ba_compare_run.R`.
* **Example 4** (`example_4/`): the four data sets of Table 3 are in `data/`
  (`x` is `NA` where `M = 1`). The code implements route (b) of Algorithm 2:
  adaptive Metropolis with the observed-data likelihood integrated by
  Gauss–Hermite quadrature, and bridge sampling. The values in the paper were
  computed with an earlier implementation of the same algorithm on the same
  data sets; the R code reproduces them up to Monte Carlo error (two runs of
  the paper differ by at most 0.2 on the log scale).
* **Five covariates** (`simulation_five_covariates/`): 800 scenarios × 100
  replicates; the run script can be stopped and relaunched (finished tasks are
  skipped) and is meant for a server, e.g.
  `Rscript Simulation-IBF-Conventional.R 30` for 30 workers. The figures of the
  paper (`images/sim_FPP.pdf`, …) are the files `results/plots/*.pdf`.
* **Ozone** (`ozone/`): `ozone_functions.R` contains the procedures that ignore
  the missingness mechanism (listwise deletion and imputed *g*-prior, IBF and
  fractional Bayes factors); `ozone_mnar_functions.R` adds the selection model
  of Section 5 (Algorithm 2, data-augmentation route) and sources
  `ozone_functions.R`. The full-data IBF depends on the random training
  samples: its PIPs can differ between the two studies (Appendix G).
* The function `mIBF()` of the package implements the same Algorithm 1 as
  `simulation_five_covariates/gBFmissing-functions-ibf.R`, with a user
  interface; the paper's results are produced by the scripts of this folder.
