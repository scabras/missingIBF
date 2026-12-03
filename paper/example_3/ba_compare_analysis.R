## =====================================================================
## ba_compare_analysis.R  --  table and figure
## Input : results/ba_logbf.rds, results/ba_prior.csv
## Output: tables on screen, results/ba_table.tex (Table 2 of the paper),
##         images/ba_priors.pdf (Figure 2)
## =====================================================================
source("ba_compare_functions.R")
res <- readRDS("results/ba_logbf.rds")
pr  <- read.csv("results/ba_prior.csv")

## log B_{gamma 0} and Monte Carlo standard errors (10 batches)
lb <- t(sapply(res, function(o) apply(o, 2, logmeanexp)))
se <- t(sapply(res, function(o) apply(o, 2, function(v)
        sd(sapply(split(v, rep(1:10, length.out = length(v))), logmeanexp)) / sqrt(10))))
B  <- rbind("null" = 1, exp(lb))
post <- sweep(B, 2, colSums(B), "/")             # equal prior model probabilities
print(round(B, 3)); print(round(lb, 3)); print(round(se, 3)); print(round(post, 3))

## Table 2: Bayes factors and, in parentheses, posterior probabilities
mlab <- c("$M_0$", "$\\{x_1\\}$", "$\\{x_2\\}$", "$\\{x_1, x_2\\}$")
cell <- matrix(sprintf("%.3f (%.3f)", B, post), nrow(B))
cell[1, ] <- sprintf("1 (%.3f)", post[1, ])
writeLines(c("\\begin{tabular}{lcccc}", "\\toprule",
  "Model & $g'=1$ & $g'=n$ & intrinsic (conditional) & intrinsic (BP form)\\\\", "\\midrule",
  paste(mlab, apply(cell, 1, paste, collapse = " & "), sep = " & ", collapse = "\\\\\n"),
  "\\\\", "\\bottomrule", "\\end{tabular}"), "results/ba_table.tex")

## figure: prior of beta_1 given sigma = 1, model {x1}
dir.create("images", showWarnings = FALSE)
pdf("images/ba_priors.pdf", width = 9, height = 4)
par(mfrow = c(1, 2), mar = c(4.2, 4.2, 1.5, 1))
lt <- c(2, 3, 1, 4); lab <- c("g' = 1", "g' = n", "intrinsic (conditional)", "intrinsic (BP form)")
matplot(pr$b, pr[, -1], type = "l", lty = lt, col = 1, xlab = expression(beta[1]),
        ylab = "prior density")
legend("topright", lab, lty = lt, bty = "n", cex = .8)
matplot(pr$b, log(pr[, -1]), type = "l", lty = lt, col = 1, xlab = expression(beta[1]),
        ylab = "log prior density")
dev.off()
