# Main simulation. For each dataset of one condition: MetaForest, recursive
# pre-selection, cross-validated final forest. Writes one file per replication:
#   data/results_raw/cond_XXX/rep_YYYY.rds
# Runs as a Slurm array (slurm/sim.slurm), one condition per task. The submit scripts
# split the 1000 replications into chunks. Existing files are skipped.
# Quick test of condition 1:  N_REPS=5 Rscript R/03_Simulation.R

library(metaforest)
library(metafor)
library(caret)
library(ranger)

source("R/01_DGP_functions.R")

####
#### Settings ####
####

# num.trees = 2000 at every fit (see checks/convergence_check.R and checks/tree_noise_check.R)
PRESELECT_REPS   <- 100
PRESELECT_CUTOFF <- 0.50

task_id  <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", "1"))   # condition
N_REPS   <- as.integer(Sys.getenv("N_REPS",   "1000"))
N_CHUNKS <- as.integer(Sys.getenv("N_CHUNKS", "1"))              # blocks the replications are split into
CHUNK    <- as.integer(Sys.getenv("CHUNK",    "1"))              # block run by this task
DATA_DIR <- Sys.getenv("DATA_DIR", "data/datasets")
RAW_DIR  <- Sys.getenv("RAW_DIR",  "data/results_raw")

# ranger ignores OMP_NUM_THREADS and would use every core of the node
NUM_THREADS <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))

reps_per_chunk <- as.integer(ceiling(N_REPS / N_CHUNKS))
rep_start <- (CHUNK - 1L) * reps_per_chunk + 1L
rep_end   <- min(CHUNK * reps_per_chunk, N_REPS)
rep_ids   <- if (rep_start > N_REPS) integer(0) else seq.int(rep_start, rep_end)

cond         <- conditions[conditions$id == task_id, ]
beta_es      <- betas[[cond$sparsity]]
beta_study   <- betas[[cond$sparsity]]
cond_dir_in  <- file.path(DATA_DIR, sprintf("cond_%03d", cond$id))
cond_dir_out <- file.path(RAW_DIR,  sprintf("cond_%03d", cond$id))
dir.create(cond_dir_out, recursive = TRUE, showWarnings = FALSE)

# R and package versions
if (task_id == 1L && CHUNK == 1L) {
  dir.create("provenance", showWarnings = FALSE)
  writeLines(
    c(capture.output(sessionInfo()),
      "", paste("RNGkind:", paste(RNGkind(), collapse = " / ")),
      paste("node:",      Sys.getenv("SLURMD_NODENAME")),
      paste("cpus/task:", Sys.getenv("SLURM_CPUS_PER_TASK"))),
    "provenance/sessionInfo_sim.txt")
}

####
#### Replications ####
####

for (r in rep_ids) {

  out_file <- file.path(cond_dir_out, sprintf("rep_%04d.rds", r))
  if (file.exists(out_file)) next

  set.seed(cond$id * 10000L + r)

  #### 1. Dataset ####
  ds <- readRDS(file.path(cond_dir_in, sprintf("rep_%04d.rds", r)))
  N  <- nrow(ds)

  #### 2. R2 of the true model ####
  X_mat        <- as.matrix(ds[, paste0("X", 1:6)])
  Z_mat        <- as.matrix(ds[, paste0("Z", 1:6)])
  y_hat_oracle <- MU + as.vector(X_mat %*% beta_es) + as.vector(Z_mat %*% beta_study)
  mse_oracle   <- mean((ds$y - y_hat_oracle)^2)
  var_y        <- var(ds$y) * (N - 1) / N
  r2_max       <- 1 - mse_oracle / var_y                                    # in this dataset
  sum_beta2       <- sum(beta_es^2) + sum(beta_study^2)
  r2_max_analytic <- sum_beta2 / (sum_beta2 + cond$tau2_total + V_BASE)     # population R2

  #### 3. Data for MetaForest ####
  mf_data <- data.frame(yi = ds$y, ds[, MOD_NAMES], vi = ds$v)
  if (cond$n_j > 1) mf_data$study <- ds$study

  # Outcomes stay NA if the fit fails
  r2_oob <- mse_oob <- tau2_initial <- tau2_residual <- NA_real_
  selected_weights <- NA_character_
  final_importance <- setNames(rep(NA_real_, 12), MOD_NAMES)
  retained_vec     <- rep(NA_integer_, 12)
  presel_prop      <- rep(NA_real_, 12)
  n_retained <- NA_integer_
  fit_status <- "ok"; fit_error <- NA_character_; fit_warns <- character(0)

  tryCatch(withCallingHandlers({

    #### 4. Initial MetaForest ####
    # MetaForest, preselect() and caret re-run the stored call, where a variable is out of
    # scope. num.trees and num.threads must therefore be literals, hence eval(bquote()).
    if (cond$n_j > 1) {
      mf_rep <- eval(bquote(
        MetaForest(yi ~ ., data = mf_data, vi = "vi", study = "study",
                   whichweights = "random", num.trees = 2000,
                   num.threads = .(NUM_THREADS))
      ))
    } else {
      mf_rep <- eval(bquote(
        MetaForest(yi ~ ., data = mf_data, vi = "vi",
                   whichweights = "random", num.trees = 2000,
                   num.threads = .(NUM_THREADS))
      ))
    }
    tau2_initial <- mf_rep$rma_before$tau2

    #### 5. Recursive pre-selection ####
    presel         <- preselect(mf_rep, replications = PRESELECT_REPS,
                                algorithm = "recursive")
    retained_names <- preselect_vars(presel, cutoff = PRESELECT_CUTOFF)
    retained_vec   <- as.integer(MOD_NAMES %in% retained_names)
    n_retained     <- length(retained_names)

    # Share of pre-selection passes in which each moderator was kept
    prop        <- colMeans(!is.na(presel$selected))
    presel_prop <- prop[match(MOD_NAMES, names(prop))]
    presel_prop[is.na(presel_prop)] <- 0

    #### 6. Cross-validated final forest ####
    # Moderators that are not retained get importance 0
    if (n_retained == 0) {

      fit_status <- "no_moderators_retained"
      final_importance[] <- 0

    } else {

      tuning_grid <- expand.grid(whichweights  = factor(c("random", "fixed", "unif")),
                                 mtry          = sort(unique(pmin(2:6, n_retained))),
                                 min.node.size = 2:6)

      if (cond$n_j > 1) {
        grouped_cv <- trainControl(   # folds keep the effect sizes of a study together
          method = "cv",
          index  = groupKFold(mf_data$study, k = min(10, length(unique(mf_data$study))))
        )
        X <- mf_data[, c("study", "vi", retained_names)]
        mf_cv <- eval(bquote(
          train(y = mf_data$yi, x = X, study = "study",
                method      = ModelInfo_mf(),
                trControl   = grouped_cv,
                tuneGrid    = tuning_grid,
                num.trees   = 2000,
                num.threads = .(NUM_THREADS))
        ))
      } else {
        grouped_cv <- trainControl(method = "cv",
                                   number = min(10, nrow(mf_data)))
        X <- mf_data[, c("vi", retained_names)]
        mf_cv <- eval(bquote(
          train(y = mf_data$yi, x = X,
                method      = ModelInfo_mf(),
                trControl   = grouped_cv,
                tuneGrid    = tuning_grid,
                num.trees   = 2000,
                num.threads = .(NUM_THREADS))
        ))
      }

      final            <- mf_cv$finalModel
      r2_oob           <- final$forest$r.squared
      mse_oob          <- final$forest$prediction.error
      tau2_residual    <- final$rma_after$tau2
      selected_weights <- as.character(mf_cv$bestTune$whichweights)

      vi_retained <- final$forest$variable.importance
      vi_retained <- vi_retained[names(vi_retained) %in% MOD_NAMES]
      final_importance[] <- 0
      final_importance[names(vi_retained)] <- vi_retained
    }

  }, warning = function(w) {
    fit_warns <<- c(fit_warns, conditionMessage(w)); invokeRestart("muffleWarning")
  }), error = function(e) {
    fit_status <<- "fit_error"; fit_error <<- conditionMessage(e)
  })

  # The second pattern is the warning of metaforest when REML does not converge
  conv_warn <- any(grepl("converge|heterogeneity using metafor::rma",
                         fit_warns, ignore.case = TRUE))

  #### 7. Save ####
  raw <- list(
    condition_id            = cond$id,
    rep                     = r,
    status                  = fit_status,
    n_retained              = n_retained,
    conv_warn               = conv_warn,
    fit_warns               = fit_warns,
    fit_error               = fit_error,
    r2_oob                  = r2_oob,
    mse_oob                 = mse_oob,
    var_y                   = var_y,
    r2_max                  = r2_max,
    r2_max_analytic         = r2_max_analytic,
    mse_oracle              = mse_oracle,
    tau2_initial            = tau2_initial,
    tau2_residual           = tau2_residual,
    selected_weights        = selected_weights,
    importance              = as.numeric(final_importance),
    retained                = retained_vec,
    preselect_prop_positive = as.numeric(presel_prop)
  )

  # Write to a temporary file first, so a stopped job leaves no incomplete result
  tmp_file <- paste0(out_file, ".tmp")
  saveRDS(raw, tmp_file)
  file.rename(tmp_file, out_file)
}
