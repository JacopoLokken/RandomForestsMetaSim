# PURPOSE
#   Generate every (condition, replication) dataset once and write it to disk,
#   so the analysis step (03) reads a frozen DGP instead of regenerating data.
#   This fixes the data across any re-analysis and decouples generation cost
#   from analysis cost.
#
# HOW IT RUNS
#   As a Slurm array: each task generates one condition (id == array index).
#   Resumable at the rep level (existing rep files are skipped), so a killed
#   task just re-fills what is missing on resubmission.
#
#   NON-CLUSTER USE: without Slurm, SLURM_ARRAY_TASK_ID defaults to 1, so a bare
#   run generates only condition 1. To generate all conditions on one machine,
#   loop the task id, e.g.:  for i in $(seq 1 351); do SLURM_ARRAY_TASK_ID=$i \
#   Rscript R/02_DGP_Pregenerate.R; done   (or remove the id subsetting below).
#
# REPRODUCIBILITY
#   Seed is deterministic per (condition, rep): cond$id * 10000 + r. It does not
#   collide with the analysis seed in 03 (that runs in a separate R session).
#
# STUDY-SPECIFIC
#   The condition count and N_REPS come from the design in 01_DGP_functions.R;
#   run as-is to reproduce. out_dir ("datasets") is the repo layout. Nothing
#   here is cluster-specific except the array-id plumbing described above.
#
# OUTPUT
#   data/datasets/conditions.rds                 the condition grid (written by task 1)
#   data/datasets/cond_XXX/rep_YYYY.rds          one file per (condition, replication)
#
# RUN (as a Slurm array):  sbatch slurm/pregen_array.slurm
################################################################################

source("R/01_DGP_functions.R")

N_REPS <- 1000   # full run

out_dir <- "data/datasets"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# cluster array: each task generates one condition (id == array index)
task_id <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", "1"))
if (task_id == 1) saveRDS(conditions, file.path(out_dir, "conditions.rds"))
conditions <- conditions[conditions$id == task_id, , drop = FALSE]


cat("Generating", nrow(conditions), "conditions x", N_REPS, "replications\n")

for (i in seq_len(nrow(conditions))) {

  cond     <- conditions[i, ]
  cond_dir <- file.path(out_dir, sprintf("cond_%03d", cond$id))
  dir.create(cond_dir, showWarnings = FALSE)

  for (r in seq_len(N_REPS)) {

    out_file <- file.path(cond_dir, sprintf("rep_%04d.rds", r))
    if (file.exists(out_file)) next   # resumability

    # Unique deterministic seed per (cond, rep). Does not collide with the
    # analysis seed in 03_Simulation1.R (that runs in a separate R session)
    seed <- cond$id * 10000L + r

    ds <- generate_dataset(
      k          = cond$k,
      n_j        = cond$n_j,
      tau2_total = cond$tau2_total,
      rho_e      = cond$rho_e,
      beta_es    = betas[[cond$sparsity]],
      beta_study = betas[[cond$sparsity]],
      seed       = seed
    )

    saveRDS(ds, out_file)
  }

  cat(sprintf("Condition %d complete.\n", cond$id))
}
