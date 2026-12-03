\name{mIBF}
\alias{mIBF}
\alias{print.mIBF}
\alias{summary.mIBF}
\alias{print.summary.mIBF}
\title{Variable selection with missing covariates via imputed intrinsic Bayes factors}
\description{
Objective Bayesian variable selection in the normal linear model when some
quantitative covariates have missing values. Every model is compared with the
null model (intercept only) through the imputed intrinsic Bayes factor (IBF):
minimal training samples are drawn from the rows with missing covariates and
completed with a multivariate normal imputation model. The interface follows
\code{Bvs} of the package \pkg{BayesVarSel}.
}
\usage{
mIBF(formula, data, models = NULL,
     prior.models = c("Constant", "ScottBerger"),
     n.keep = 10, J = 50, L = 50, burnin = 200, thin = 5,
     seed = NULL, verbose = TRUE)

\method{print}{mIBF}(x, digits = 3, ...)

\method{summary}{mIBF}(object, ...)
}
\arguments{
  \item{formula}{a formula \code{y ~ x1 + x2 + ...} with the response and the
    candidate covariates (main effects only; \code{y ~ .} is allowed). The
    intercept is included in every model.}
  \item{data}{a data frame with the response and the covariates. The covariates
    must be numeric and may contain \code{NA}. Rows with a missing response
    are removed.}
  \item{models}{optional list of models. Either a list whose elements are
    character vectors of covariate names (or vectors of column indices), or a
    0/1 matrix with one column per covariate and one row per model. The null
    model is always added. If \code{NULL} (default) all the \eqn{2^p} models
    are considered; at most \eqn{p = 20} covariates are allowed.}
  \item{prior.models}{prior on the model space: \code{"Constant"} (default,
    uniform over the models) or \code{"ScottBerger"}, with
    \eqn{P(M_\gamma) = 1/\{(p+1){p \choose p_\gamma}\}}{P(M_gamma) = 1/((p+1) choose(p, p_gamma))}.
    With a user-supplied list of models the prior is normalised over the list.}
  \item{n.keep}{number of most probable models to report (default 10).}
  \item{J}{number of imputations (completed data sets).}
  \item{L}{number of minimal training samples per model.}
  \item{burnin, thin}{burn-in and thinning of the data-augmentation sampler of
    the imputations.}
  \item{seed}{optional seed of the random number generator.}
  \item{verbose}{if \code{TRUE}, messages and a progress bar are shown.}
  \item{x, object}{an object of class \code{"mIBF"}.}
  \item{digits}{number of digits in the printed output.}
  \item{\dots}{not used.}
}
\details{
Let \eqn{I_{miss}} be the rows with at least one missing covariate. The
covariates follow the imputation model \eqn{x_i \sim N_p(\mu, \Sigma)}{x_i ~ N_p(mu, Sigma)}
with prior \eqn{|\Sigma|^{-(p+1)/2}}{|Sigma|^(-(p+1)/2)}, and \code{J} completed data
sets \eqn{d^{(j)}}{d^(j)} are drawn by data augmentation. For model
\eqn{M_\gamma}{M_gamma} with \eqn{p_\gamma}{p_gamma} covariates, \code{L} sets of
\eqn{p_\gamma + 2}{p_gamma + 2} rows are drawn once from \eqn{I_{miss}} (from all
rows if \eqn{I_{miss}} has fewer rows) and used for every imputation. The
arithmetic imputed IBF is
\deqn{B^{AI}_{\gamma 0} = \frac{1}{J}\sum_{j=1}^J B^N_{\gamma 0}(d^{(j)})\,
  \frac{1}{L}\sum_{l=1}^L B^N_{0\gamma}(d^{(l,j)}),}{B_gamma0 = mean_j [ B^N_gamma0(d^(j)) mean_l B^N_0gamma(d^(l,j)) ],}
where \eqn{B^N} is the Bayes factor with the default prior
\eqn{\pi^N(\beta_0, \beta_\gamma, \sigma^2) \propto 1/\sigma^2}{pi(beta0, beta, sigma^2) = 1/sigma^2}
and \eqn{d^{(l,j)}}{d^(l,j)} is the \eqn{l}-th training sample of the
\eqn{j}-th completed data set. The imputed IBF corresponds to a proper intrinsic
prior, and since every model is compared with the null model the posterior
probabilities are those of a single Bayesian model, also when the model space
contains non-nested models.

If no covariate is missing, the arithmetic IBF of Berger and Pericchi (1996)
for the complete data is computed, with training samples drawn from all rows.

The computing time grows with the number of models times \code{J} times
\code{L}; with many covariates, reduce \code{J} and \code{L} or provide a list
of \code{models}.
}
\value{
An object of class \code{"mIBF"}, a list with components
  \item{call}{the matched call.}
  \item{variables}{names of the covariates.}
  \item{n, p}{number of rows used and number of covariates.}
  \item{n.incomplete, prop.missing}{number of rows with missing covariates and
    proportion of missing values of each covariate.}
  \item{J, L, prior.models}{settings used.}
  \item{models}{0/1 matrix of the models (null model in the first row).}
  \item{model.labels}{labels of the models.}
  \item{logBF, BF}{log Bayes factors and Bayes factors of all models against
    the null model.}
  \item{PostProb}{posterior probabilities of all models.}
  \item{inclprob}{posterior inclusion probabilities of the covariates.}
  \item{HPM}{highest posterior probability model (0/1 vector).}
  \item{MPM}{median probability model: the covariates with inclusion
    probability at least 1/2 (Barbieri and Berger, 2004).}
  \item{MPM.in.models}{whether the median probability model belongs to the
    model space.}
  \item{top}{data frame with the \code{n.keep} most probable models, their
    Bayes factors and posterior probabilities.}
}
\references{
Berger, J. O. and Pericchi, L. R. (1996). The intrinsic Bayes factor for model
selection and prediction. \emph{Journal of the American Statistical
Association}, 91, 109--122.

Barbieri, M. M. and Berger, J. O. (2004). Optimal predictive model selection.
\emph{The Annals of Statistics}, 32, 870--897.

Scott, J. G. and Berger, J. O. (2010). Bayes and empirical-Bayes multiplicity
adjustment in the variable-selection problem. \emph{The Annals of Statistics},
38, 2587--2619.

Garcia-Donato, G., Castellanos, M. E., Cabras, S., Quiros, A. and Forte, A.
(2025). Model uncertainty and missing data: an objective Bayesian perspective.
\emph{Bayesian Analysis}, 20, 1677--1778.
}
\author{Stefano Cabras}
\examples{
## air quality data: the response has 37 missing values (rows removed),
## Solar.R has missing values in 5 of the remaining rows
fit <- mIBF(log(Ozone) ~ Solar.R + Wind + Temp, data = airquality,
            J = 10, L = 10, seed = 1, verbose = FALSE)
fit
summary(fit)
fit$BF                      # Bayes factors of all models against the null model
fit$inclprob                # posterior inclusion probabilities

## simulated data: 6 correlated covariates, about 10 per cent of the values missing
set.seed(2)
n <- 80; p <- 6
R <- 0.5^abs(outer(1:p, 1:p, "-"))
X <- matrix(rnorm(n * p), n) \%*\% chol(R)
colnames(X) <- paste0("x", 1:p)
y <- 1 + X[, 1] - X[, 3] + rnorm(n)
X[sample(n * p, round(0.1 * n * p))] <- NA
dat <- data.frame(y, X)
fit2 <- mIBF(y ~ ., data = dat, prior.models = "ScottBerger", n.keep = 5,
             J = 10, L = 10, seed = 3, verbose = FALSE)
fit2

## a user-supplied list of models
fit3 <- mIBF(y ~ ., data = dat, models = list("x1", c("x1", "x3"), c("x1", "x2", "x3")),
             J = 10, L = 10, seed = 3, verbose = FALSE)
fit3$PostProb
}
\keyword{models}
\keyword{regression}
