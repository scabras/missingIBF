## =====================================================================
## ibf_examples_analysis.R  --  analysis and plots of the results
## Input : results/ex1.csv, results/ex2.csv (from ibf_examples_run.R)
## Output: summary on screen, images/bf_check_examples.pdf (Figure 1 of the paper)
## =====================================================================
res1 <- read.csv("results/ex1.csv")
res2 <- read.csv("results/ex2.csv")

## differences of log Bayes factors: 5%, 50%, 95% quantiles, max |.|, correlation
cmp <- function(a, b) {
  d <- a - b
  round(c(q05 = quantile(d, .05, names = FALSE), q50 = median(d),
          q95 = quantile(d, .95, names = FALSE), maxabs = max(abs(d)),
          cor = cor(a, b)), 3)
}
tab <- rbind(
  "Ex1: B_hat (harmonic) - B^I"         = cmp(res1$B_hat, res1$B_I),
  "Ex1: B^AI (arithmetic) - B^I"        = cmp(res1$B_AI, res1$B_I),
  "Ex2: B^EI (expected) - B^I"          = cmp(res2$B_EI, res2$B_I),
  "Ex2: B^AI - B^I"                     = cmp(res2$B_AI, res2$B_I),
  "Ex2: B^AI - B^I,c (Prop. 7)"         = cmp(res2$B_AI, res2$B_Ic),
  "Ex2: B^I,c - B^I"                    = cmp(res2$B_Ic, res2$B_I))
print(tab)

## figure: log Bayes factors of Algorithm 1 against the intrinsic ones
dir.create("images", showWarnings = FALSE)
pdf("images/bf_check_examples.pdf", width = 9, height = 4.5)
par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2, 1))
plot(res1$B_I, res1$B_hat, pch = 19, cex = .7,
     xlab = expression(log~B[10]~"(intrinsic prior)"),
     ylab = expression(log~B[10]~"(Algorithm 1)"), main = "Example 1")
points(res1$B_I, res1$B_AI, pch = 1, cex = .7, col = "grey50")
abline(0, 1, lty = 2)
legend("topleft", c("harmonic combination", "arithmetic combination"),
       pch = c(19, 1), col = c("black", "grey50"), bty = "n", cex = .8)
plot(res2$B_I, res2$B_EI, pch = 19, cex = .7,
     xlab = expression(log~B[10]~"(intrinsic prior)"),
     ylab = expression(log~B[10]~"(Algorithm 1)"), main = "Example 2")
points(res2$B_I, res2$B_AI, pch = 1, cex = .7, col = "grey50")
abline(0, 1, lty = 2)
legend("topleft", c("expected training samples", "observed training responses"),
       pch = c(19, 1), col = c("black", "grey50"), bty = "n", cex = .8)
dev.off()
