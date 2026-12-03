## =====================================================================
## ozone_analysis.R  --  analysis and plots of the results of ozone_run.R
## Paper: Appendix G. Output:
##   images/ozone_pip.pdf           Figure 7 (Figure 1 of BA with the IBF and FBF added)
##   results/ozone_oracle_table.tex Table 7 (PIPs of the oracles)
##   results/ozone_table.tex        Table 8 (MAE, SD, MPM agreement)
##   results/ozone_summary.csv, results/ozone_tests.csv (paired tests)
## =====================================================================
library(ggplot2)
oracle <- readRDS("results/ozone_oracle.rds")

## Table 7: PIPs of the oracles (full data)
olab <- c(g = "$g$-prior Bayes factor", IBF = "IBF", FBF = "FBF")
writeLines(c("\\begin{tabular}{lrrrrrrr}", "\\toprule",
  paste("Oracle &", paste0("$x_{", 4:10, "}$", collapse = " & "), "\\\\"), "\\midrule",
  sprintf("%s & %s \\\\", olab, sapply(names(olab), function(o)
    paste(sprintf("%.2f", oracle[[o]]), collapse = " & "))),
  "\\bottomrule", "\\end{tabular}"), "results/ozone_oracle_table.tex")
files  <- Sys.glob("results/ozone_[0-9]*.rds")
lev    <- as.numeric(sub(".*ozone_([0-9]+)\\.rds$", "\\1", files))
res    <- lapply(files, function(f)              # drop replicates that failed
  Filter(function(z) is.list(z) && !is.null(z$pip), readRDS(f)))

## realised missingness (BA: about 37, 60 and 74% of incomplete rows)
miss <- do.call(rbind, Map(function(rr, q) data.frame(level = q,
  t(sapply(rr, `[[`, "miss")), t(sapply(rr, `[[`, "acceptance"))), res, lev))
print(aggregate(. ~ level, miss, mean), digits = 3)

## long format: level, replicate, method, variable, inclusion probability
long <- do.call(rbind, Map(function(rr, q) do.call(rbind, lapply(seq_along(rr), function(r) {
  P <- rr[[r]]$pip
  data.frame(level = q, rep = r, method = rownames(P)[row(P)],
             variable = colnames(P)[col(P)], pip = as.vector(P))
})), res, lev))
est <- subset(long, !grepl("oracle", method))

## errors with respect to the oracle of the same Bayes factor ("own") and to
## the oracle g-BF used in BA; MPM decision equal to that of the own oracle
fam         <- sub("gprime", "g", sub("^(LD|imp)_", "", est$method))   # g, IBF, FBF
est$own     <- do.call(cbind, oracle)[cbind(est$variable, fam)]
est$err_own <- abs(est$pip - est$own)
est$err_g   <- abs(est$pip - oracle$g[est$variable])
est$hit     <- (est$pip > 0.5) == (est$own > 0.5)

rep_sum <- aggregate(cbind(err_own, err_g, hit) ~ level + method + rep, est, mean)
rep_sum$mpm_ok <- rep_sum$hit == 1
summ <- aggregate(cbind(MAE_own = err_own, MAE_g = err_g, MPM_agree = mpm_ok) ~
                    level + method, rep_sum, mean)
sds  <- aggregate(pip ~ level + method + variable, est, sd)
summ <- merge(summ, aggregate(cbind(mean_SD = pip) ~ level + method, sds, mean))
print(summ, digits = 3)
write.csv(summ, "results/ozone_summary.csv", row.names = FALSE)

## paired comparisons of the per-replicate MAE of the imputed IBF with the
## other imputed Bayes factors (Wilcoxon signed-rank test, Bonferroni over
## levels and comparisons); diff < 0: the IBF is closer to the oracle
pairs <- list(c("imp_IBF", "imp_gprime"), c("imp_IBF", "imp_FBF"))
nt <- length(unique(rep_sum$level)) * length(pairs)
tests <- do.call(rbind, lapply(pairs, function(pr) {
  ab <- merge(subset(rep_sum, method == pr[1]), subset(rep_sum, method == pr[2]),
              by = c("level", "rep"), suffixes = c(".1", ".2"))
  do.call(rbind, lapply(split(ab, ab$level), function(z) {
    d1 <- z$err_own.1 - z$err_own.2; d2 <- z$err_g.1 - z$err_g.2
    data.frame(comparison = paste(pr, collapse = " - "), level = z$level[1],
               diff_own = mean(d1), se_own = sd(d1) / sqrt(nrow(z)),
               p_own = min(1, nt * wilcox.test(d1)$p.value),
               diff_g = mean(d2), se_g = sd(d2) / sqrt(nrow(z)),
               p_g = min(1, nt * wilcox.test(d2)$p.value))
  }))
}))
print(tests, digits = 3)
write.csv(tests, "results/ozone_tests.csv", row.names = FALSE)

## figure: as Figure 1 of BA, with the IBF and the FBF added
lab <- c(LD_g = "listwise g-BF", imp_gprime = "imputed g'-BF",
         LD_IBF = "listwise IBF", imp_IBF = "imputed IBF",
         LD_FBF = "listwise FBF", imp_FBF = "imputed FBF")
col <- setNames(c("#A6CEE3", "#1F78B4", "#FDBF6F", "#FF7F00", "#CAB2D6", "#6A3D9A"), lab)
vlab <- function(v) ifelse(v %in% paste0("x", 6:10), paste0(v, "*"), v)  # *: with NAs
est$Method <- factor(lab[est$method], levels = lab)
est$Var    <- factor(vlab(est$variable), levels = vlab(paste0("x", 4:10)))
est$Level  <- factor(paste0(est$level, "% missing per variable"))
ref <- function(v) data.frame(Var = factor(vlab(names(v)), levels = levels(est$Var)), pip = v)
fig <- ggplot(est, aes(Var, pip, fill = Method)) +
  geom_boxplot(outlier.size = 0.2, linewidth = 0.25, width = 0.8,
               position = position_dodge(0.84)) +
  geom_point(data = ref(oracle$g), aes(Var, pip), inherit.aes = FALSE,
             colour = "red", shape = 15, size = 1.8, position = position_nudge(x = -0.28)) +
  geom_point(data = ref(oracle$IBF), aes(Var, pip), inherit.aes = FALSE,
             colour = "red", shape = 17, size = 1.8) +
  geom_point(data = ref(oracle$FBF), aes(Var, pip), inherit.aes = FALSE,
             colour = "red", shape = 18, size = 2.2, position = position_nudge(x = 0.28)) +
  scale_fill_manual(values = col) + facet_grid(Level ~ .) +
  labs(x = NULL, y = "Posterior inclusion probability", fill = NULL,
       caption = "Red: full-data oracle g-BF (squares), IBF (triangles) and FBF (diamonds).") +
  theme_bw() + theme(legend.position = "bottom")
dir.create("images", showWarnings = FALSE)
ggsave("images/ozone_pip.pdf", fig, width = 11, height = 9)

## LaTeX table for the paper
tlab <- c(LD_g = "listwise $g$-BF", imp_gprime = "imputed $g'$-BF",
          LD_IBF = "listwise IBF", imp_IBF = "imputed IBF",
          LD_FBF = "listwise FBF", imp_FBF = "imputed FBF")
tab <- summ[order(summ$level, match(summ$method, names(tlab))), ]
writeLines(c("\\begin{tabular}{llrrrr}", "\\toprule",
  "Missing & Method & MAE (own oracle) & MAE (oracle $g$-BF) & SD & MPM agreement \\\\",
  "\\midrule",
  sprintf("%d\\%% & %s & %.3f & %.3f & %.3f & %.2f \\\\", tab$level, tlab[tab$method],
          tab$MAE_own, tab$MAE_g, tab$mean_SD, tab$MPM_agree),
  "\\bottomrule", "\\end{tabular}"), "results/ozone_table.tex")
