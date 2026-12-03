## =====================================================================
## ozone_mnar_analysis.R  --  analysis and plots of ozone_mnar_run.R
## Paper: Appendix H. Output:
##   images/mnar_pip_z0.pdf         Figure 8 (PIPs, MCAR control); mnar_pip_z2.pdf (MNAR)
##   images/mnar_pmnar.pdf          Figure 9 (posterior probability of MNAR)
##   images/mnar_beta.pdf           Figure 10 (error of the posterior mean of beta)
##   results/mnar_oracle_table.tex  Table 9 (PIPs of the oracles)
##   results/mnar_table.tex         Table 10 (MAE, SD, MPM agreement)
##   results/mnar_summary.csv, mnar_tests.csv, mnar_beta.csv, mnar_pmnar.csv
## =====================================================================
library(ggplot2)
oracle <- readRDS("results/mnar_oracle.rds")
beta_IP   <- oracle$IP$beta                  # model-averaged beta, full data
oracle$IP <- oracle$IP$pip

## Table 9: PIPs of the oracles (full data)
olab <- c(g = "$g$-prior Bayes factor", IBF = "IBF", FBF = "FBF",
          IP = "intrinsic prior (selection IBF)")
writeLines(c("\\begin{tabular}{lrrrrrrr}", "\\toprule",
  paste("Oracle &", paste0("$x_{", 4:10, "}$", collapse = " & "), "\\\\"), "\\midrule",
  sprintf("%s & %s \\\\", olab, sapply(names(olab), function(o)
    paste(sprintf("%.2f", oracle[[o]]), collapse = " & "))),
  "\\bottomrule", "\\end{tabular}"), "results/mnar_oracle_table.tex")
files  <- Sys.glob("results/mnar_z*.rds")
zeta   <- as.numeric(sub(".*mnar_z([0-9.]+)_([0-9]+)\\.rds$", "\\1", files))
lev    <- as.numeric(sub(".*mnar_z([0-9.]+)_([0-9]+)\\.rds$", "\\2", files))
res    <- lapply(files, function(f)              # drop replicates that failed
  Filter(function(z) is.list(z) && !is.null(z$pip), readRDS(f)))

## realised missingness
miss <- do.call(rbind, Map(function(rr, z, q) data.frame(zeta = z, level = q,
  t(sapply(rr, `[[`, "miss"))), res, zeta, lev))
print(aggregate(. ~ zeta + level, miss, mean), digits = 3)

## long format of the inclusion probabilities (oracles excluded)
long <- do.call(rbind, Map(function(rr, z, q) do.call(rbind, lapply(seq_along(rr), function(r) {
  P <- rr[[r]]$pip
  data.frame(zeta = z, level = q, rep = r, method = rownames(P)[row(P)],
             variable = colnames(P)[col(P)], pip = as.vector(P))
})), res, zeta, lev))
est <- subset(long, !grepl("oracle", method) & !is.na(pip))

## errors with respect to the oracle of the same Bayes factor ("own": g, IBF,
## FBF, or the intrinsic prior IP of Algorithm 2) and to the oracle g-BF
fam <- ifelse(est$method %in% c("IBF_MAR", "IBF_MNAR"), "IP",
              sub("gprime", "g", sub("^(LD|imp)_", "", est$method)))
est$own     <- do.call(cbind, oracle)[cbind(est$variable, fam)]
est$err_own <- abs(est$pip - est$own)
est$err_g   <- abs(est$pip - oracle$g[est$variable])
est$hit     <- (est$pip > 0.5) == (est$own > 0.5)

rep_sum <- aggregate(cbind(err_own, err_g, hit) ~ zeta + level + method + rep, est, mean)
rep_sum$mpm_ok <- rep_sum$hit == 1
summ <- aggregate(cbind(MAE_own = err_own, MAE_g = err_g, MPM_agree = mpm_ok) ~
                    zeta + level + method, rep_sum, mean)
sds  <- aggregate(pip ~ zeta + level + method + variable, est, sd)
summ <- merge(summ, aggregate(cbind(mean_SD = pip) ~ zeta + level + method, sds, mean))
print(summ, digits = 3)
write.csv(summ, "results/mnar_summary.csv", row.names = FALSE)

## paired comparisons of the per-replicate MAE (own oracle and oracle g-BF) of
## IBF_MNAR with the other methods (Wilcoxon signed-rank test, Bonferroni);
## diff < 0: IBF_MNAR is closer to the oracle
others <- setdiff(unique(rep_sum$method), "IBF_MNAR")
nt <- nrow(unique(rep_sum[, c("zeta", "level")])) * length(others)
tests <- do.call(rbind, lapply(others, function(m2) {
  ab <- merge(subset(rep_sum, method == "IBF_MNAR"), subset(rep_sum, method == m2),
              by = c("zeta", "level", "rep"), suffixes = c(".1", ".2"))
  do.call(rbind, lapply(split(ab, list(ab$zeta, ab$level), drop = TRUE), function(z) {
    d1 <- z$err_own.1 - z$err_own.2; d2 <- z$err_g.1 - z$err_g.2
    data.frame(comparison = paste("IBF_MNAR -", m2), zeta = z$zeta[1], level = z$level[1],
               diff_own = mean(d1), p_own = min(1, nt * wilcox.test(d1)$p.value),
               diff_g = mean(d2), p_g = min(1, nt * wilcox.test(d2)$p.value))
  }))
}))
print(tests, digits = 3)
write.csv(tests, "results/mnar_tests.csv", row.names = FALSE)

## model-averaged posterior mean of beta of the two samplers of Algorithm 2,
## compared with the full-data value: bias and root mean squared error
bl <- do.call(rbind, Map(function(rr, z, q) do.call(rbind, lapply(seq_along(rr), function(r) {
  B <- rr[[r]]$beta
  data.frame(zeta = z, level = q, rep = r, method = rownames(B)[row(B)],
             variable = colnames(B)[col(B)], beta = as.vector(B))
})), res, zeta, lev))
bl <- subset(bl, !is.na(beta))
bl$err <- bl$beta - beta_IP[bl$variable]
bsum <- aggregate(err ~ zeta + level + method + variable, bl,
                  function(e) c(bias = mean(e), rmse = sqrt(mean(e^2))))
bsum <- do.call(data.frame, bsum)
print(bsum, digits = 3)
write.csv(bsum, "results/mnar_beta.csv", row.names = FALSE)

## posterior probability that the mechanism of each column is MNAR
pm <- do.call(rbind, Map(function(rr, z, q) data.frame(zeta = z, level = q,
  variable = unlist(lapply(rr, function(o) names(o$pmnar))),
  pmnar = unlist(lapply(rr, `[[`, "pmnar"))), res, zeta, lev))
pms <- aggregate(pmnar ~ zeta + level + variable, pm,
                 function(v) c(mean = mean(v), detect = mean(v > 0.5)))
pms <- do.call(data.frame, pms)
print(pms, digits = 3)
write.csv(pms, "results/mnar_pmnar.csv", row.names = FALSE)

## figures
lab <- c(LD_g = "listwise g-BF", imp_gprime = "imputed g'-BF", imp_FBF = "imputed FBF",
         imp_IBF = "imputed IBF (MAR)", IBF_MAR = "selection IBF, MAR",
         IBF_MNAR = "selection IBF, MNAR")
col <- setNames(c("#A6CEE3", "#1F78B4", "#6A3D9A", "#FDBF6F", "#B2DF8A", "#E31A1C"), lab)
vlab <- function(v) ifelse(v %in% paste0("x", 6:10), paste0(v, "*"), v)   # *: with NAs
fd <- subset(est, method %in% names(lab))
fd$Method <- factor(lab[fd$method], levels = lab)
fd$Var    <- factor(vlab(fd$variable), levels = vlab(paste0("x", 4:10)))
fd$Level  <- factor(paste0(fd$level, "% missing per variable"))
ref <- rbind(data.frame(Var = factor(vlab(names(oracle$g)), levels = levels(fd$Var)),
                        pip = oracle$g, Oracle = "oracle g-BF"),
             data.frame(Var = factor(vlab(names(oracle$IP)), levels = levels(fd$Var)),
                        pip = oracle$IP, Oracle = "oracle intrinsic prior"))
dir.create("images", showWarnings = FALSE)
for (z in unique(fd$zeta)) {
  fig <- ggplot(subset(fd, zeta == z), aes(Var, pip, fill = Method)) +
    geom_boxplot(outlier.size = 0.2, linewidth = 0.25, width = 0.8,
                 position = position_dodge(0.84)) +
    geom_point(data = ref, aes(Var, pip, shape = Oracle), inherit.aes = FALSE,
               colour = "black", size = 2) +
    scale_fill_manual(values = col) + scale_shape_manual(values = c(15, 17)) +
    facet_grid(Level ~ .) +
    labs(x = NULL, y = "Posterior inclusion probability", fill = NULL, shape = NULL,
         title = if (z == 0) "MCAR (zeta = 0)" else sprintf("MNAR (zeta = %g)", z)) +
    theme_bw() + theme(legend.position = "bottom")
  ggsave(sprintf("images/mnar_pip_z%g.pdf", z), fig, width = 11, height = 9)
}
pm$Scenario <- factor(ifelse(pm$zeta == 0, "MCAR", sprintf("MNAR (zeta = %g)", pm$zeta)))
fig <- ggplot(pm, aes(variable, pmnar, fill = Scenario)) +
  geom_boxplot(outlier.size = 0.2, linewidth = 0.25) +
  facet_grid(. ~ paste0(level, "% missing per variable")) +
  labs(x = NULL, y = "Posterior probability of MNAR", fill = NULL) +
  theme_bw() + theme(legend.position = "bottom")
ggsave("images/mnar_pmnar.pdf", fig, width = 10, height = 4)
bl$Method <- factor(c(IBF_MAR = "selection IBF, MAR", IBF_MNAR = "selection IBF, MNAR")[bl$method])
fig <- ggplot(subset(bl, zeta > 0), aes(vlab(variable), err, fill = Method)) +
  geom_hline(yintercept = 0, linetype = 2) +
  geom_boxplot(outlier.size = 0.2, linewidth = 0.25) +
  facet_grid(paste0(level, "% missing per variable") ~ .) +
  labs(x = NULL, y = "Posterior mean of beta minus full-data value", fill = NULL) +
  theme_bw() + theme(legend.position = "bottom")
ggsave("images/mnar_beta.pdf", fig, width = 9, height = 8)

## LaTeX table for the paper
tlab <- c(LD_g = "listwise $g$-BF", LD_IBF = "listwise IBF", LD_FBF = "listwise FBF",
          imp_gprime = "imputed $g'$-BF", imp_IBF = "imputed IBF (MAR)",
          imp_FBF = "imputed FBF", IBF_MAR = "selection IBF, MAR",
          IBF_MNAR = "selection IBF, MNAR")
tab <- summ[order(summ$zeta, summ$level, match(summ$method, names(tlab))), ]
writeLines(c("\\begin{tabular}{rllrrrr}", "\\toprule",
  "$\\zeta$ & Missing & Method & MAE (own oracle) & MAE (oracle $g$-BF) & SD & MPM agreement \\\\",
  "\\midrule",
  sprintf("%g & %d\\%% & %s & %.3f & %.3f & %.3f & %.2f \\\\", tab$zeta, tab$level,
          tlab[tab$method], tab$MAE_own, tab$MAE_g, tab$mean_SD, tab$MPM_agree),
  "\\bottomrule", "\\end{tabular}"), "results/mnar_table.tex")
