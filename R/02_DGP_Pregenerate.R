# Generates the 1000 datasets of one condition and writes one file per dataset:
#   data/datasets/cond_XXX/rep_YYYY.rds
# Runs as a Slurm array (slurm/pregen_array.slurm), one condition per task.
# Without Slurm only condition 1 is generated; loop SLURM_ARRAY_TASK_ID over 1..351 for all.
# Existing files are skipped, so a stopped run can be resubmitted.

source("R/01_DGP_functions.R")

N_REPS  <- 1000
out_dir <- "data/datasets"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

task_id <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", "1"))
if (task_id == 1) saveRDS(conditions, file.path(out_dir, "conditions.rds"))

cond     <- conditions[conditions$id == task_id, ]
cond_dir <- file.path(out_dir, sprintf("cond_%03d", cond$id))
dir.create(cond_dir, showWarnings = FALSE)

for (r in seq_len(N_REPS)) {

  out_file <- file.path(cond_dir, sprintf("rep_%04d.rds", r))
  if (file.exists(out_file)) next

  ds <- generate_dataset(
    k          = cond$k,
    n_j        = cond$n_j,
    tau2_total = cond$tau2_total,
    rho_e      = cond$rho_e,
    beta_es    = betas[[cond$sparsity]],
    beta_study = betas[[cond$sparsity]],
    seed       = cond$id * 10000L + r   # one seed per (condition, replication)
  )

  saveRDS(ds, out_file)
}
