# PURPOSE
#   Companion to convergence_check.R. The convergence plot shows
#   flatness by eye on an auto-scaled axis. This measures the two quantities
#   that actually drive the num.trees choice, on the WORST cell:
#
#     (1) BIAS  - how much the OOB R2 point estimate shifts with tree count
#                 (mean R2 across seeds, per tree count). If the mean at 2000 is
#                 close to the mean at 7000, low-tree bias is negligible.
#
#     (2) NOISE - the forest's own Monte Carlo SD at a fixed tree count (SD of
#                 R2 across ranger seeds on the SAME dataset): the forest-
#                 internal noise floor. Compare it to the across-REPLICATION SD
#                 of R2 for this cell in the real run. If NOISE(2000) is small
#                 next to that replication SD, 2000 is defensible on the
#                 outcome-relevant criterion, whatever the curve looks like.
#
# REPRODUCIBILITY
#   N_SEEDS distinct deterministic seeds per tree count (SEED_BASE + 1..N_SEEDS)
#   num.threads = 1 so the reported SD is pure seed noise and the table
#   reproduces exactly.
#
# PREREQUISITE
#   Pregenerated datasets must exist (run 02_DGP_Pregenerate.R first).
#   Reads data/datasets/cond_XXX/rep_0001.rds.
#
# STUDY-SPECIFIC
#   CID (the worst cell) and TREE_GRID are ours. Repick the worst cell and grid
#   for a different design. Not cluster-specific: runs anywhere R and the
#   datasets are present. Small (N_SEEDS x |TREE_GRID| fits), a few minutes.
#
# OUTPUT
#   provenance/tree_noise_summary.csv   mean_R2 and SD_seeds per tree count
#   provenance/tree_noise_raw.csv       per-seed R2 values
#   (both also printed)
#
# RUN (interactive node fine; e.g. int-2 on Fox):  Rscript checks/tree_noise_check.R

library(metaforest)
source("R/01_DGP_functions.R")

CID       <- 111                    # STUDY-SPECIFIC worst cell: k=20, n_j=3, sparse, tau2=0.16, rho_e=0.8
N_SEEDS   <- 20
TREE_GRID <- c(2000, 5000, 10000, 20000)
SEED_BASE <- 20250626L

cond <- conditions[conditions$id == CID, ]

ds <- readRDS(sprintf("data/datasets/cond_%03d/rep_0001.rds", CID))
mf_data <- data.frame(yi = ds$y, ds[, MOD_NAMES], vi = ds$v, stringsAsFactors = FALSE)
if (cond$n_j > 1) mf_data$study <- ds$study   # study only for clustered cells

# num.trees must be a literal baked into the call via bquote(): with study passed,
# MetaForest replays its stored call in the clustered back-end, where a plain
# variable (here a local function arg) is out of scope (the same constraint as
# the initial MetaForest sites in 03). num.threads = 1 is already a literal.
r2_once <- function(ntrees, seed) {
  set.seed(seed)
  cl <- if (cond$n_j > 1) {
    bquote(MetaForest(yi ~ ., data = mf_data, vi = "vi", study = "study",
                      whichweights = "random", num.trees = .(ntrees),
                      num.threads = 1))
  } else {
    bquote(MetaForest(yi ~ ., data = mf_data, vi = "vi",
                      whichweights = "random", num.trees = .(ntrees),
                      num.threads = 1))
  }
  eval(cl)$forest$r.squared
}

raw_mat    <- matrix(NA_real_, nrow = N_SEEDS, ncol = length(TREE_GRID),
                     dimnames = list(NULL, paste0("trees_", TREE_GRID)))
summary_df <- data.frame(trees = TREE_GRID, mean_R2 = NA_real_, SD_seeds = NA_real_)

cat(sprintf("Cell %d  |  %d ranger seeds per tree count  |  seed base %d\n\n",
            CID, N_SEEDS, SEED_BASE))
cat(sprintf("%8s  %10s  %12s\n", "trees", "mean_R2", "SD_seeds"))
for (j in seq_along(TREE_GRID)) {
  nt <- TREE_GRID[j]
  v  <- vapply(seq_len(N_SEEDS), function(s) r2_once(nt, SEED_BASE + s), numeric(1))
  raw_mat[, j]           <- v
  summary_df$mean_R2[j]  <- mean(v)
  summary_df$SD_seeds[j] <- sd(v)
  cat(sprintf("%8d  %10.4f  %12.5f\n", nt, mean(v), sd(v)))
}

dir.create("provenance", showWarnings = FALSE)
write.csv(summary_df, "provenance/tree_noise_summary.csv", row.names = FALSE)
write.csv(data.frame(seed_idx = seq_len(N_SEEDS), raw_mat),
          "provenance/tree_noise_raw.csv", row.names = FALSE)

cat("\nWrote provenance/tree_noise_summary.csv and provenance/tree_noise_raw.csv\n")
cat("Read: mean_R2 = bias vs tree count; SD_seeds = forest noise floor.\n")
cat("Decision: if SD_seeds at 2000 is small next to the rep-to-rep SD of R2\n")
cat("for this cell, keep 2000. Otherwise raise (5000 = the bend, 7000 = flat).\n")
