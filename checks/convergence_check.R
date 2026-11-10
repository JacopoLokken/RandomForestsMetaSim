# PURPOSE
#   Choose num.trees for the MetaForest CHE simulation on defensible grounds.
#   Fits MetaForest at a high tree ceiling on three representative cells
#   (best / medium / worst signal) and plots cumulative out-of-bag error against
#   number of trees. The tree count at which the worse curve flattens sets
#   num.trees for the full run, to stay conservative
#
# REASON
#   num.trees is a bias/variance/cost knob. The choice should be shown. 
#
# REPRODUCIBILITY
#   Fixed SEED and num.threads = 1 make every fit deterministic. Do not change
#   the seed if you want to reproduce our figure.
#
# PREREQUISITE
#   Pregenerated datasets must exist (run 02_DGP_Pregenerate.R first).
#   Reads data/datasets/cond_XXX/rep_0001.rds.
#
# STUDY-SPECIFIC
#   The three cell definitions below are tied to our factor levels. For a
#   different design, repick representative best/medium/worst cells. Nothing
#   here is cluster-specific. It runs anywhere R and the datasets are present.
#
# OUTPUT 
#   checks/convergence_check.pdf             one OOB-vs-trees page per cell
#   provenance/sessionInfo_convergence.txt   package versions
#
# RUN
#   Rscript checks/convergence_check.R
#   Then retrieve checks/convergence_check.pdf (WinSCP or any file transfer) to view.

library(metaforest)
source("R/01_DGP_functions.R")

SEED      <- 20250626   # reproducibility seed (record in preregistration)
MAX_TREES <- 20000      # high ceiling; we read the flattening point off the curve

pick <- function(...) subset(conditions, ...)$id[1]

# Three representative cells across the signal-to-noise spectrum.
# STUDY-SPECIFIC: these factor-level combinations are ours; repick for your design.
id_best   <- pick(k == 100 & n_j == 10 & sparsity == "dense"    & tau2_total == 0.01 & rho_e == 0.0)
id_medium <- pick(k == 40  & n_j == 5  & sparsity == "moderate" & tau2_total == 0.04 & rho_e == 0.2)
id_worst  <- pick(k == 20  & n_j == 3  & sparsity == "sparse"   & tau2_total == 0.16 & rho_e == 0.8)

cells <- c(best = id_best, medium = id_medium, worst = id_worst)

fit_one <- function(cid) {
  cond <- conditions[conditions$id == cid, ]
  ds   <- readRDS(sprintf("data/datasets/cond_%03d/rep_0001.rds", cid))
  mf_data <- data.frame(yi = ds$y, ds[, MOD_NAMES], vi = ds$v,
                        stringsAsFactors = FALSE)
  if (cond$n_j > 1) mf_data$study <- ds$study

  set.seed(SEED)
  if (cond$n_j > 1) {
    fit <- MetaForest(yi ~ ., data = mf_data, vi = "vi", study = "study",
                      whichweights = "random", num.trees = MAX_TREES,
                      num.threads = 1)
  } else {
    fit <- MetaForest(yi ~ ., data = mf_data, vi = "vi",
                      whichweights = "random", num.trees = MAX_TREES,
                      num.threads = 1)
  }
  list(cond = cond, fit = fit)
}

pdf("checks/convergence_check.pdf", width = 9, height = 6)
cat(sprintf("Seed = %d   Max trees = %d\n\n", SEED, MAX_TREES))
for (nm in names(cells)) {
  res  <- fit_one(cells[[nm]])
  cond <- res$cond
  ttl  <- sprintf("%s case  |  condition %d:  k=%d  n_j=%d  tau2=%.2f  rho=%.1f  %s (%s)",
                  toupper(nm), cond$id, cond$k, cond$n_j, cond$tau2_total,
                  cond$rho_e, cond$sparsity, cond$dep)
  p <- plot(res$fit)
  p <- tryCatch(p + ggplot2::ggtitle(ttl), error = function(e) p)
  print(p)
  cat(sprintf("%-7s  cond %3d   OOB_R2 at %d trees = %.5f\n",
              nm, cond$id, MAX_TREES, res$fit$forest$r.squared))
}

writeLines(capture.output(sessionInfo()), "provenance/sessionInfo_convergence.txt")

dev.off()
cat("\nWrote checks/convergence_check.pdf\n")
