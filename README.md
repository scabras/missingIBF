# missingIBF

**Intrinsic Bayes factors for variable selection with missing covariates**

`missingIBF` is an R package for objective Bayesian variable selection in the
normal linear model when some quantitative covariates have missing values. It
implements the *imputed intrinsic Bayes factor* (IBF) of

> Cabras, S. (2026). *Objective Bayesian model selection with missing data via
> intrinsic Bayes factors*. Manuscript.

The repository also contains the R code that reproduces every numerical result
of the paper (folder [`paper/`](paper/README.md)).

## The method in brief

The intrinsic Bayes factor of Berger and Pericchi (1996) removes the arbitrary
constants of improper default priors by using minimal training samples, and
has no tuning constant. With missing covariates:

1. the covariates follow the imputation model x<sub>i</sub> ~ N<sub>p</sub>(μ, Σ),
   and `J` completed data sets are drawn by data augmentation;
2. for every model, `L` minimal training samples (p<sub>γ</sub> + 2 rows) are
   drawn once from the rows with missing covariates, so that the calibration of
   the Bayes factor reflects the uncertainty of the imputation;
3. the Bayes factor of each model against the null model (intercept only) is

   B<sub>γ0</sub> = (1/J) Σ<sub>j</sub> B<sup>N</sup><sub>γ0</sub>(d<sup>(j)</sup>) · (1/L) Σ<sub>l</sub> B<sup>N</sup><sub>0γ</sub>(d<sup>(l,j)</sup>),

   where B<sup>N</sup> is the Bayes factor with the default prior 1/σ².

The imputed IBF corresponds to a proper intrinsic prior; since every model is
compared with the null model, the posterior probabilities are coherent over
the whole model space, nested or not. No constant such as the *g* of the
*g*-priors has to be chosen.

## Installation

```r
# install.packages("remotes")
remotes::install_github("scabras/missingIBF")
```

The package uses base R only (`stats`, `utils`).

## Usage

`mIBF()` has an interface similar to `Bvs()` of the package
[BayesVarSel](https://CRAN.R-project.org/package=BayesVarSel):

```r
library(missingIBF)

## air quality data: rows with a missing response are removed; Solar.R has
## missing values in the remaining rows
fit <- mIBF(log(Ozone) ~ Solar.R + Wind + Temp, data = airquality, seed = 1)
fit                 # most probable models, inclusion probabilities, MPM
summary(fit)        # inclusion probabilities, HPM and MPM
fit$BF              # Bayes factors of all models against the null model
fit$PostProb        # posterior probabilities of all models
```

A larger example with simulated data and the Scott–Berger prior on the model
space:

```r
set.seed(2)
n <- 100; p <- 8
R <- 0.5^abs(outer(1:p, 1:p, "-"))
X <- matrix(rnorm(n * p), n) %*% chol(R)
colnames(X) <- paste0("x", 1:p)
y <- 1 + X[, 1] - X[, 3] + 0.5 * X[, 5] + rnorm(n)
X[sample(n * p, 0.1 * n * p)] <- NA          # 10% of the values missing
dat <- data.frame(y, X)

fit <- mIBF(y ~ ., data = dat, prior.models = "ScottBerger", n.keep = 15)
fit$inclprob
fit$MPM
```

### Main arguments

| Argument | Meaning |
|---|---|
| `formula`, `data` | response and candidate covariates (numeric, possibly with `NA`); `y ~ .` is allowed |
| `models` | optional list of models: a list of character vectors of covariate names, or a 0/1 matrix. By default all 2<sup>p</sup> models (p ≤ 20) |
| `prior.models` | `"Constant"` (uniform, default) or `"ScottBerger"` |
| `n.keep` | number of most probable models reported (default 10) |
| `J`, `L` | number of imputations and of training samples per model (default 50 and 50) |
| `burnin`, `thin` | settings of the data-augmentation sampler |
| `seed` | seed of the random numbers |

### Output

An object of class `"mIBF"` with, among others: `BF` and `logBF` (Bayes
factors of all models against the null model), `PostProb` (posterior
probabilities of all models), `top` (the `n.keep` most probable models),
`inclprob` (posterior inclusion probabilities), `HPM` (highest posterior
model) and `MPM` (median probability model: the covariates with inclusion
probability at least 1/2).

### Computing time

The time grows with (number of models) × `J` × `L`. With all 2<sup>p</sup>
models it is a matter of seconds or minutes up to p ≈ 10; for larger p reduce
`J` and `L` or give a list of `models`. If no covariate is missing, the
arithmetic IBF of the complete data is computed (`J = 1`).

### Scope

Only quantitative covariates are allowed, because they are imputed with a
multivariate normal model; the missingness is assumed to be ignorable (MAR).
Missing values not at random are treated in Section 5 of the paper; the code is
in [`paper/ozone`](paper/ozone) and [`paper/example_4`](paper/example_4).

## Reproducing the paper

See [`paper/README.md`](paper/README.md): one folder per example or study, each
with a script that generates the results and a script that produces the
tables and figures.

## License

MIT, see [LICENSE.md](LICENSE.md).
# missingIBF
