# Choice of num.trees: mean and SD of the out-of-bag R2 over 20 forest seeds, on one
# dataset of the worst cell, at 2000 to 20000 trees.
# Needs the datasets of 02.  Run:  Rscript checks/tree_noise_check.R

library(metaforest)
source("R/01_DGP_functions.R")

CID       <- 111   # k = 20, n_j = 3, sparse, tau2_total = 0.16, rho_e = 0.8
N_SEEDS   <- 20
TREE_GRID <- c(2000, 5000, 10000, 20000)
SEED_BASE <- 20250626L

ds      <- readRDS(sprintf("data/datasets/cond_%03d/rep_0001.rds", CID))
mf_data <- data.frame(yi = ds$y, ds[, MOD_NAMES], vi = ds$v, study = ds$study)

# num.trees must be a literal in the call, as in R/03_Simulation.R
r2_once <- function(ntrees, seed) {
  set.seed(seed)
  eval(bquote(MetaForest(yi ~ ., data = mf_data, vi = "vi", study = "study",
                         whichweights = "random", num.trees = .(ntrees),
                         num.threads = 1)))$forest$r.squared
}

r2 <- sapply(TREE_GRID, function(nt) sapply(seq_len(N_SEEDS), function(s) r2_once(nt, SEED_BASE + s)))
colnames(r2) <- paste0("trees_", TREE_GRID)
summary_df <- data.frame(trees = TREE_GRID, mean_R2 = colMeans(r2), SD_seeds = apply(r2, 2, sd))
print(summary_df, row.names = FALSE)

dir.create("provenance", showWarnings = FALSE)
write.csv(summary_df, "provenance/tree_noise_summary.csv", row.names = FALSE)
write.csv(data.frame(seed_idx = seq_len(N_SEEDS), r2), "provenance/tree_noise_raw.csv", row.names = FALSE)
