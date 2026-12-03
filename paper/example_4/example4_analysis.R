## =====================================================================
## example4_analysis.R  --  Table 3 and Figure 3 of the paper
## Input : results/ex4_logbf.rds, results/ip_draws.rds (example4_run.R)
## Output: results/ex4_table.tex (Table 3), images/ip_logit.pdf (Figure 3)
## =====================================================================
res <- readRDS("results/ex4_logbf.rds")

## Table 3: log Bayes factors against M00 and posterior probabilities with equal
## prior probabilities, averaged over the two runs
lab <- c(beta0_phi0 = "(0,0)", beta1_phi0 = "(1,0)", beta0_phi3 = "(0,3)", beta1_phi3 = "(1,3)")
rows <- sapply(res, function(r) {
  P  <- t(apply(r$logB, 1, function(l) exp(l - max(l)) / sum(exp(l - max(l)))))
  lb <- colMeans(r$logB)
  sprintf("$%s$ & %d & $%.1f$ & $%.1f$ & $%.1f$ & %.3f & %.3f & %.3f & %.3f \\\\",
          lab[[r$scenario]], r$m, lb[2], lb[3], lb[4],
          mean(P[, 1]), mean(P[, 2]), mean(P[, 3]), mean(P[, 4]))
})
writeLines(c("\\begin{tabular}{lrrrrcccc}", "\\toprule",
  paste("$(\\beta_1,\\phi_1)$ & $m$ & $\\log B_{10}$ & $\\log B_{01}$ & $\\log B_{11}$ &",
        "$P(M_{00})$ & $P(M_{10})$ & $P(M_{01})$ & $P(M_{11})$\\\\"),
  "\\midrule", rows, "\\bottomrule", "\\end{tabular}"), "results/ex4_table.tex")
writeLines(rows)

## Figure 3: intrinsic prior of the standardised slope zeta = nu2 phi1
z   <- readRDS("results/ip_draws.rds")[, "zeta"]
med <- median(abs(z))                       # scale of the Cauchy with the same median |zeta|
dir.create("images", showWarnings = FALSE)
pdf("images/ip_logit.pdf", width = 9, height = 4)
par(mfrow = c(1, 2), mar = c(4.2, 4.2, 1.5, 1))
inr <- abs(z) < 20
dz  <- density(z[inr], from = -15, to = 15, n = 601)
plot(dz$x, dz$y * mean(inr), type = "l", xlab = expression(zeta), ylab = "density")
curve(dcauchy(x, 0, med), add = TRUE, lty = 2)
legend("topright", c("intrinsic prior", sprintf("Cauchy(0, %.2f)", med)),
       lty = 1:2, bty = "n", cex = .8)
tt <- 10^seq(-1, 3, length.out = 200)
sv <- sapply(tt, function(t) mean(abs(z) > t)); ok <- sv > 0
plot(tt[ok], sv[ok], type = "l", log = "xy", xlab = "t",
     ylab = expression(P(abs(zeta) > t)))
lines(tt, 2 * pcauchy(tt, 0, med, lower.tail = FALSE), lty = 2)
dev.off()
cat("median |zeta| =", round(med, 2), "\n")
