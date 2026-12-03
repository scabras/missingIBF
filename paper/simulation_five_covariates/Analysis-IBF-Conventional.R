## =====================================================================
## Analysis-IBF-Conventional.R  --  analysis of the simulation results
## Paper: Section 6.1 and Appendix F. Run from this folder.
##
## Reads the output of Simulation-IBF-Conventional.R and
##  1. builds a data base with, for every simulated data set and method
##     (g' = 1, g' = n, IBF), the false positive proportion (FPP) and the false
##     negative proportion (FNP) of the median probability model (MPM), and
##     its test-sample MSE:
##       FPP = (inactive covariates in the MPM) / (inactive covariates),
##       FNP = (active covariates not in the MPM) / (active covariates),
##     FNP is NA when the true model is the null model;
##     the data sets with signal = 0 have no active covariate: they are pooled
##     with those with p.true = 0 into the scenario 'under the null' (p.true = 0);
##  2. summarises it by scenario: mean, standard deviation, replicates;
##  3. selects the scenarios to report (filters in the list 'shown');
##  4. writes a LaTeX table with the settings of the selected scenarios;
##  5. plots, for every measure, the mean against the sample size:
##     columns = under the null and 1, 2, 3 active covariates,
##     rows = share of missing values,
##     colour = rho, symbol and line type = method,
##     bars = mean +/- k.se standard errors of the mean.
## Output (folder 'results'):
##   sim-ibf-db.RData      db (one row per data set and method), db.sum (by scenario)
##   sim-ibf-summary.csv   db.sum
##   sim-ibf-scenarios.tex table of the scenarios shown in the plots (Table 4; needs booktabs)
##   plots/<measure>.pdf   Figures 4-6 of the paper (FPP, FNP, MSE)
##   sim-ibf-levels.tex    Table 5 (means by share of missing values)
##   sim-ibf-signif.tex    Table 6 (significant paired differences)
## =====================================================================
library(ggplot2)

file.simul <- "res-sim-ibf-conventional.RData"   # output of the simulation
out.dir    <- "results"
k.se       <- 2      # half-width of the bars, in standard errors of the mean
dir.create(file.path(out.dir, "plots"), recursive = TRUE, showWarnings = FALSE)

load(file.simul)     # rr, scenarios, models
methods <- c(g1 = "g' = 1", gn = "g' = n", IBF = "IBF")   # g' as in the paper
p       <- ncol(models)

## ---------------------------------------------------------------------
## 1. Data base: one row per data set and method
## ---------------------------------------------------------------------
ids <- vapply(rr, function(r) r$id.sim, numeric(1))
sc  <- scenarios[match(ids, scenarios$id.sim),
                 c("id.sim", "signal", "sample.size", "p.miss", "p.true", "rho.sim")]
rownames(sc) <- NULL
truth <- vapply(rr, function(r) as.numeric(r$true.model), numeric(p))          # p x N
sel   <- vapply(rr, function(r) 1 * r$mpm[, names(methods)], matrix(0, p, 3))  # p x 3 x N
mse   <- vapply(rr, function(r) r$MSE[names(methods)], numeric(3))             # 3 x N

db <- do.call(rbind, lapply(seq_along(methods), function(m) {
  s <- matrix(sel[, m, ], p)                       # MPM of method m, p x N
  data.frame(sc, method = methods[[m]],
             FPP = colSums(s * (1 - truth)) / colSums(1 - truth),   # p - p.true > 0
             FNP = ifelse(colSums(truth) > 0,
                          colSums((1 - s) * truth) / colSums(truth), NA),
             MSE = mse[m, ])
}))
db$method <- factor(db$method, levels = methods)

## Under the null: with signal = 0 no covariate is active, whatever p.true
## (p.true only decides which covariates have missing values). These data sets
## are pooled with those with p.true = 0; signal is then a constant beta.
db$p.true[db$signal == 0] <- 0
beta <- unique(db$signal[db$p.true > 0])
stopifnot(length(beta) == 1)              # one coefficient for the active covariates

## ---------------------------------------------------------------------
## 2. Summary by scenario and method
## ---------------------------------------------------------------------
keys   <- c("sample.size", "p.miss", "p.true", "rho.sim", "method")
db.sum <- do.call(rbind, lapply(c("FPP", "FNP", "MSE"), function(v) {
  a <- aggregate(db[v], db[keys], function(x) {
    x <- x[!is.na(x)]; c(mean = mean(x), sd = sd(x), nrep = length(x)) })
  a <- data.frame(a[keys], measure = v, a[[v]])
  a[a$nrep > 0, ]                                  # drops FNP when no covariate is active
}))
db.sum$method <- factor(db.sum$method, levels = methods)
db.sum$se <- db.sum$sd / sqrt(db.sum$nrep)
db.sum$lo <- db.sum$mean - k.se * db.sum$se
db.sum$hi <- db.sum$mean + k.se * db.sum$se
prop <- db.sum$measure %in% c("FPP", "FNP")      # proportions: intervals within [0, 1]
db.sum$lo[prop] <- pmax(db.sum$lo[prop], 0)
db.sum$hi[prop] <- pmin(db.sum$hi[prop], 1)

save(db, db.sum, file = file.path(out.dir, "sim-ibf-db.RData"))
write.csv(db.sum, file.path(out.dir, "sim-ibf-summary.csv"), row.names = FALSE)

## ---------------------------------------------------------------------
## 3. Scenarios shown in the plots and in the table (edit the filters here)
## ---------------------------------------------------------------------
## Each element restricts one factor to the values given; NULL keeps them all.
shown <- list(sample.size = NULL,        # e.g. c(60, 80, 100)
              p.miss      = NULL,        # e.g. c(0.1, 0.3, 0.75)
              p.true      = NULL,        # e.g. 0:3 (0 = under the null)
              rho.sim     = c(0, 0.5, 0.75),   # rho = 0.99 excluded (too extreme)
              method      = NULL,        # e.g. c("g' = n", "IBF")
              measure     = NULL)        # e.g. c("FNP", "MSE")
in.set <- function(x, v) if (is.numeric(x)) round(x, 8) %in% round(v, 8) else x %in% v
d.plot <- db.sum
for (f in names(shown))
  if (!is.null(shown[[f]])) d.plot <- d.plot[in.set(d.plot[[f]], shown[[f]]), ]
d.plot <- droplevels(d.plot)

## ---------------------------------------------------------------------
## 4. LaTeX table of the scenarios shown
## ---------------------------------------------------------------------
fmt  <- function(x) paste(format(sort(unique(x)), trim = TRUE, drop0trailing = TRUE),
                          collapse = ", ")
tex.row <- function(a, b) sprintf("%s & %s \\\\", a, b)
fac  <- c("sample.size", "p.miss", "p.true", "rho.sim")
n.sc <- nrow(unique(d.plot[fac]))                          # scenarios with results
n.cr <- prod(sapply(d.plot[fac], function(x) length(unique(x))))  # fully crossed
tex.method <- setNames(c("$g' = 1$", "$g' = n$", "IBF"), methods)
rng  <- function(x) { r <- range(x); if (r[1] == r[2]) r[1] else sprintf("%d--%d", r[1], r[2]) }
null <- d.plot$p.true == 0

tab <- c(
  "\\begin{table}[ht]", "\\centering",
  sprintf("\\caption{Simulation scenarios shown in the figures: %d %s.%s}", n.sc,
          if (n.sc == n.cr) "scenarios, all factors fully crossed"
          else sprintf("of the %d combinations of the factors below", n.cr),
          if (any(null)) paste(" Under the null no covariate is active: this scenario pools",
                               "the data sets generated with coefficient 0, for any number of",
                               "covariates with missing values, and those generated with no",
                               "active covariate.") else ""),
  "\\label{tab:sim-scenarios}",
  "\\begin{tabular}{ll}", "\\toprule",
  tex.row("Setting", "Values"), "\\midrule",
  if (any(!null)) tex.row("Coefficient of the active covariates", fmt(beta)),
  tex.row("Sample size $n$", fmt(d.plot$sample.size)),
  tex.row("Rows with a missing value (\\%)", fmt(100 * d.plot$p.miss)),
  tex.row("Number of active covariates (0 = under the null)", fmt(d.plot$p.true)),
  tex.row("Correlation of the continuous covariates $\\rho$", fmt(d.plot$rho.sim)),
  tex.row("Methods", paste(tex.method[levels(d.plot$method)], collapse = ", ")),
  "\\midrule",
  "\\multicolumn{2}{l}{\\emph{Fixed settings}} \\\\",
  tex.row("Continuous / dummy covariates", paste(fmt(scenarios$p.cont), "/", fmt(scenarios$p.disc))),
  tex.row("Completed designs $J$", fmt(scenarios$J)),
  tex.row("Training samples per model $L$ (IBF)", fmt(scenarios$L)),
  tex.row("Test sample (\\% of the complete cases)", fmt(100 * scenarios$p.sample.test)),
  if (any(null))  tex.row("Replicates per scenario, under the null", rng(d.plot$nrep[null])),
  if (any(!null)) tex.row("Replicates per scenario, active covariates", rng(d.plot$nrep[!null])),
  "\\bottomrule", "\\end{tabular}", "\\end{table}")
writeLines(tab, file.path(out.dir, "sim-ibf-scenarios.tex"))

## ---------------------------------------------------------------------
## 5. Plots: one per measure, all values of rho in each panel
## ---------------------------------------------------------------------
lab.active <- function(x) ifelse(x == "0", "under the null", paste("active covariates:", x))
lab.miss   <- function(x) paste0("missing: ", 100 * as.numeric(x), "%")
y.lab <- c(FPP = "Mean false positive proportion of the MPM",
           FNP = "Mean false negative proportion of the MPM",
           MSE = "Mean test-sample MSE of the MPM")
dodge <- position_dodge(width = 7)        # sample sizes are 10 apart

plot.measure <- function(d, v) {
  d$rho <- factor(d$rho.sim)               # one colour per value of rho
  ggplot(d, aes(sample.size, mean, colour = rho, shape = method, linetype = method,
                group = interaction(method, rho))) +
    geom_line(position = dodge) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, position = dodge) +
    geom_point(size = 1.8, position = dodge) +
    facet_grid(p.miss ~ p.true,
               labeller = labeller(p.true = lab.active, p.miss = lab.miss)) +
    scale_x_continuous(breaks = sort(unique(d$sample.size))) +
    scale_shape_manual(values = setNames(c(16, 17, 1), methods)) +
    scale_colour_viridis_d(end = 0.85) +
    (if (v %in% c("FPP", "FNP"))                     # proportions: y axis in [0, 1]
       scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.25))) +
    labs(x = "Sample size n", y = y.lab[[v]], colour = expression(rho),
         shape = NULL, linetype = NULL,
         title = v,
         caption = sprintf(paste("Points: mean over replicates; bars: mean \u00b1 %g standard",
                                 "errors (clipped to [0, 1] for proportions)."), k.se)) +
    theme_minimal() +
    theme(legend.position = "bottom", legend.box = "vertical")
}

for (v in unique(d.plot$measure)) {
  d <- d.plot[d.plot$measure == v, ]
  ggsave(file.path(out.dir, "plots", paste0(v, ".pdf")), plot.measure(d, v),
         width = 11, height = 11)
}

## ---------------------------------------------------------------------
## 6. Tables 5 and 6 of the paper (rho in {0, 0.5, 0.75}):
##    means by share of missing values, and number of scenarios in which the
##    paired difference between the IBF and each imputed g'-prior is
##    significant (two-sided z test, 5% level, Bonferroni over the scenarios
##    tested; for FNP only the scenarios in which the differences are not all
##    zero are tested)
## ---------------------------------------------------------------------
dd <- db[in.set(db$rho.sim, c(0, 0.5, 0.75)), ]

## Table 5
t5 <- do.call(cbind, lapply(c("FPP", "FNP", "MSE"), function(v)
  tapply(dd[[v]], list(dd$p.miss, dd$method), mean, na.rm = TRUE)))
print(round(t5, 3))
writeLines(c("\\begin{tabular}{lrrrrrrrrr}", "\\toprule",
  " & \\multicolumn{3}{c}{FPP} & \\multicolumn{3}{c}{FNP} & \\multicolumn{3}{c}{MSE} \\\\",
  paste0("Missing & ", paste(rep(tex.method, 3), collapse = " & "), " \\\\"), "\\midrule",
  sprintf("%g\\%% & %s \\\\", 100 * as.numeric(rownames(t5)),
          apply(matrix(sprintf("%.3f", t5), nrow(t5)), 1, paste, collapse = " & ")),
  "\\bottomrule", "\\end{tabular}"), file.path(out.dir, "sim-ibf-levels.tex"))

## Table 6
key <- c("id.sim", "sample.size", "p.miss", "p.true", "rho.sim")
by.method <- function(m) dd[dd$method == methods[[m]], c(key, "FPP", "FNP", "MSE")]
t6 <- do.call(rbind, lapply(c("g1", "gn"), function(m) {
  ab <- merge(by.method("IBF"), by.method(m), by = key, suffixes = c(".IBF", ".ref"))
  do.call(rbind, lapply(c("FPP", "FNP", "MSE"), function(v) {
    d  <- ab[[paste0(v, ".IBF")]] - ab[[paste0(v, ".ref")]]
    s  <- split(d, ab[c("sample.size", "p.miss", "p.true", "rho.sim")], drop = TRUE)
    st <- t(vapply(s, function(x) {
      x <- x[!is.na(x)]
      if (length(x) < 2 || all(x == 0)) return(c(NA_real_, NA_real_))
      c(mean(x), mean(x) / (sd(x) / sqrt(length(x))))
    }, numeric(2)))
    st  <- st[!is.na(st[, 1]), , drop = FALSE]
    sig <- 2 * pnorm(-abs(st[, 2])) < 0.05 / nrow(st)
    data.frame(comparison = m, measure = v, tested = nrow(st),
               IBF.lower = sum(sig & st[, 1] < 0), IBF.higher = sum(sig & st[, 1] > 0))
  }))
}))
print(t6)
c6 <- c("tested", "IBF.lower", "IBF.higher")
writeLines(c("\\begin{tabular}{lrrrrrr}", "\\toprule",
  paste0(" & \\multicolumn{3}{c}{IBF vs ", tex.method[["g' = 1"]], "} & ",
         "\\multicolumn{3}{c}{IBF vs ", tex.method[["g' = n"]], "} \\\\"),
  "Measure & tested & IBF lower & IBF higher & tested & IBF lower & IBF higher \\\\",
  "\\midrule",
  sprintf("%s & %s \\\\", c("FPP", "FNP", "MSE"),
          apply(cbind(t6[t6$comparison == "g1", c6], t6[t6$comparison == "gn", c6]), 1,
                paste, collapse = " & ")),
  "\\bottomrule", "\\end{tabular}"), file.path(out.dir, "sim-ibf-signif.tex"))
