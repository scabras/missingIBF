## =====================================================================
## Simulation-IBF-Conventional.R  --  generation of the results (no plots)
## Paper: Section 6.1 and Appendix F (Figures 4-6, Tables 4-6).
##
## Linear regression with p = 5 covariates (3 continuous, 2 dummies) and
## missing values in the continuous covariates. For every simulated data set
## three variable-selection procedures are compared, all based on the same
## J completed designs X^(j) drawn by data augmentation (MC.imputation):
##   g1  : imputed g'-prior of Garcia-Donato et al. (2025), g' = 1
##   gn  : imputed g'-prior, g' = n
##   IBF : imputed intrinsic Bayes factor (Algorithm 1)
## For each method we store log B_{gamma0} and Pr(M_gamma | y) for the 32
## models, the inclusion probabilities, the median probability model (MPM)
## and the MSE of the MPM on a test sample of complete cases.
##
## Run from this folder. The full study (800 scenarios x 100 replicates) is
## long: run it on a server. Usage (one BLAS thread per worker):
##   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
##     nohup Rscript Simulation-IBF-Conventional.R [ncores] [ntest] > sim.log 2>&1 &
##   ncores : number of workers (default: all cores minus 2)
##   ntest  : if > 0, run only that many tasks (timing check)
## The script can be relaunched: finished tasks are skipped.
## Output: res-sim-ibf-conventional.RData with
##   scenarios (one row per task), models (32 x 5) and rr (list of results).
## =====================================================================
library(parallel)
source("gBFmissing-functions-ibf.R")

args   <- commandArgs(trailingOnly = TRUE)
ncores <- if (length(args) >= 1) as.integer(args[1]) else max(1, detectCores() - 2)
ntest  <- if (length(args) >= 2) as.integer(args[2]) else 0

file.simul <- "res-sim-ibf-conventional.RData"
temp.dir   <- "tmp-sim-ibf"                 # one .rds per task (local disk)
if (ntest > 0) { file.simul <- sub("\\.RData$", "-test.RData", file.simul)
                 temp.dir   <- paste0(temp.dir, "-test") }
dir.create(temp.dir, showWarnings = FALSE)
temp.dir <- normalizePath(temp.dir)                    # absolute paths for the workers
fun.file <- normalizePath("gBFmissing-functions-ibf.R")

## ---------------------------------------------------------------------
## Scenarios (as in the earlier version of the study)
## ---------------------------------------------------------------------
nrep <- 100
s1 <- expand.grid(signal      = c(0, 2),
                  sample.size = seq(60, 100, by = 10),
                  p.miss      = c(0.1, 0.2, 0.3, 0.5, 0.75),
                  p.true      = 0:3,
                  rho.sim     = c(0, 0.5, 0.75, 0.99))
s1$p.cont <- 3; s1$p.disc <- 2
s1$J <- 50                 # completed designs X^(j)
s1$L <- 50                 # training samples per model (IBF)
s1$p.sample.test <- 0.3    # share of the complete cases used as test sample
scenarios <- s1[rep(seq_len(nrow(s1)), each = nrep), ]
scenarios$id.sim <- seq_len(nrow(scenarios))          # also the seed of the task
rownames(scenarios) <- NULL

p      <- s1$p.cont[1] + s1$p.disc[1]
models <- all.models(p, c(paste0("C", 1:s1$p.cont[1]), paste0("D", 1:s1$p.disc[1])))

## ---------------------------------------------------------------------
## One task: data generation, model selection and prediction
## ---------------------------------------------------------------------
one.task <- function(k) {
  sc <- scenarios[k, ]
  set.seed(sc$id.sim)
  n <- sc$sample.size

  ## covariates: equicorrelated continuous ones, independent Bernoulli(1/2) dummies
  R <- matrix(sc$rho.sim, sc$p.cont, sc$p.cont); diag(R) <- 1
  X <- cbind(matrix(rnorm(n * sc$p.cont), n) %*% chol(R),
             matrix(rbinom(n * sc$p.disc, 1, 0.5), n))
  colnames(X) <- colnames(models)

  ## response: true model contains C1, ..., C_{p.true} with coefficient 'signal'
  true.model <- as.integer(seq_len(p) <= sc$p.true & sc$signal != 0)
  y <- drop(1 + X[, seq_len(sc$p.true), drop = FALSE] %*% rep(sc$signal, sc$p.true) + rnorm(n))

  ## missing values: the first m rows lose one entry each, cycling over
  ## columns 1, ..., max(p.true, 1) (continuous covariates only)
  m  <- floor(n * sc$p.miss)
  kk <- max(sc$p.true, 1)
  X[cbind(seq_len(m), (seq_len(m) - 1) %% kk + 1)] <- NA

  ## test sample: a share of the complete cases; training sample: the rest
  cc     <- which(complete.cases(X))
  i.test <- cc[sample.int(length(cc), floor(sc$p.sample.test * length(cc)))]
  y.tr <- y[-i.test]; X.tr <- X[-i.test, ]
  y.te <- y[i.test];  X.te <- X[i.test, , drop = FALSE]

  ## completed designs, shared by the three methods
  imp <- MC.imputation(X.tr, J = sc$J)

  fits <- list(g1  = Bvs.missing(y.tr, X.tr, imp, g.value = 1),
               gn  = Bvs.missing(y.tr, X.tr, imp, g.value = length(y.tr)),
               IBF = Bvs.missing.ibf(y.tr, X.tr, imp, L = sc$L))

  sel <- lapply(fits, mpm)
  list(id.sim     = sc$id.sim,
       scenario   = sc,
       true.model = true.model,
       logBF      = sapply(fits, function(f) f[, "logBF"]),        # 32 x 3
       postprob   = sapply(fits, function(f) f[, "postprob"]),     # 32 x 3
       inclprob   = sapply(sel, `[[`, "inclprob"),                 #  5 x 3
       mpm        = sapply(sel, `[[`, "mpm"),                      #  5 x 3
       MSE        = sapply(sel, function(s) mse.mpm(s$mpm, y.tr, imp, y.te, X.te)))
}

## wrapper: atomic write of the result, errors logged to err_*.rds
run.task <- function(k) {
  f <- file.path(temp.dir, sprintf("res_%06d.rds", k))
  out <- tryCatch(one.task(k), error = function(e) e)
  if (inherits(out, "error")) {
    saveRDS(conditionMessage(out), file.path(temp.dir, sprintf("err_%06d.rds", k)))
    return(FALSE)
  }
  tmp <- paste0(f, ".tmp"); saveRDS(out, tmp); file.rename(tmp, f)
  unlink(file.path(temp.dir, sprintf("err_%06d.rds", k)))
  TRUE
}

## ---------------------------------------------------------------------
## Parallel run (load balanced; finished tasks are skipped)
## ---------------------------------------------------------------------
done <- as.integer(sub("res_([0-9]+)\\.rds", "\\1",
                       list.files(temp.dir, pattern = "^res_[0-9]+\\.rds$")))
set.seed(1)
todo <- setdiff(sample(nrow(scenarios)), done)        # random order balances the load
if (ntest > 0) todo <- head(todo, ntest)
message(sprintf("tasks: %d | done: %d | to do: %d | workers: %d",
                nrow(scenarios), length(done), length(todo), ncores))

t0 <- Sys.time()
if (length(todo) > 0) {
  cl <- makeCluster(ncores)
  clusterExport(cl, c("scenarios", "models", "p", "temp.dir", "fun.file", "one.task"))
  clusterEvalQ(cl, source(fun.file))
  ok <- unlist(clusterApplyLB(cl, todo, run.task))
  stopCluster(cl)
  message(sprintf("finished: %d | errors: %d | time: %.1f min", sum(ok), sum(!ok),
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}

## ---------------------------------------------------------------------
## Collect the results in a single RData file
## ---------------------------------------------------------------------
files <- list.files(temp.dir, pattern = "^res_[0-9]+\\.rds$", full.names = TRUE)
rr    <- lapply(files, readRDS)
save(rr, scenarios, models, file = file.simul)
n.err <- length(list.files(temp.dir, pattern = "^err_"))
message(sprintf("saved %d results in %s (%d errors: see %s/err_*.rds, relaunch to retry)",
                length(rr), file.simul, n.err, temp.dir))
