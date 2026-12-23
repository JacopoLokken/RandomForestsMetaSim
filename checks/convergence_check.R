# Choice of num.trees: out-of-bag error against the number of trees, up to 20000, for a
# best, a medium and a worst cell. One page per cell in checks/convergence_check.pdf.
# Needs the datasets of 02.  Run:  Rscript checks/convergence_check.R

library(metaforest)
source("R/01_DGP_functions.R")

SEED      <- 20250626
MAX_TREES <- 20000

pick  <- function(...) subset(conditions, ...)$id[1]
cells <- c(
  best   = pick(k == 100 & n_j == 10 & sparsity == "dense"    & tau2_total == 0.01 & rho_e == 0.0),
  medium = pick(k == 40  & n_j == 5  & sparsity == "moderate" & tau2_total == 0.04 & rho_e == 0.2),
  worst  = pick(k == 20  & n_j == 3  & sparsity == "sparse"   & tau2_total == 0.16 & rho_e == 0.8))

pdf("checks/convergence_check.pdf", width = 9, height = 6)
for (nm in names(cells)) {
  cond    <- conditions[conditions$id == cells[[nm]], ]
  ds      <- readRDS(sprintf("data/datasets/cond_%03d/rep_0001.rds", cond$id))
  mf_data <- data.frame(yi = ds$y, ds[, MOD_NAMES], vi = ds$v, study = ds$study)

  set.seed(SEED)
  fit <- MetaForest(yi ~ ., data = mf_data, vi = "vi", study = "study",
                    whichweights = "random", num.trees = MAX_TREES,
                    num.threads = 1)
  title <- sprintf("%s case  |  condition %d:  k=%d  n_j=%d  tau2=%.2f  rho=%.1f  %s (%s)",
                   toupper(nm), cond$id, cond$k, cond$n_j, cond$tau2_total,
                   cond$rho_e, cond$sparsity, cond$dep)
  print(plot(fit) + ggplot2::ggtitle(title))
}
dev.off()

dir.create("provenance", showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), "provenance/sessionInfo_convergence.txt")
