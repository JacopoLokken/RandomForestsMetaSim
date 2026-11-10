# PURPOSE
#   The main analysis. For each replication of each condition, loads the
#   pregenerated dataset (from 02), fits MetaForest (initial fit -> recursive
#   pre-selection -> cross-validated final model), and writes one raw result
#   file per rep. Aggregation into outcomes happens later, in 04_Results.R.
#
# WHAT EACH REP RECORDS
#   OOB R2 and MSE, two R2_max references (per-rep empirical oracle and the
#   analytical population value), initial/residual tau2, the selected weighting
#   scheme, variable importance, retained-moderator flags, pre-selection
#   proportions, and a fit status. Everything is pre-initialised to NA so a
#   caught fit error still writes a complete, well-formed file.
#
# HOW IT RUNS
#   As a Slurm array (one condition per task) x rep chunking (one rep-block per
#   task), driven by the submit scripts. Resumable at the rep level: every rep
#   writes its own file atomically (tmp + rename) and existing files are skipped,
#   so blocks fill in any order across separate submissions.
#
# CLUSTER-SPECIFIC (read from the environment)
#   SLURM_ARRAY_TASK_ID  which condition this task analyses (Slurm-set)
#   SLURM_CPUS_PER_TASK  pins ranger threads (see the thread-pinning note below)
#   N_REPS, N_CHUNKS, CHUNK, DATA_DIR, RAW_DIR   set by submit_light.sh /
#                        submit_heavy.sh (defaults reproduce a bare single-task run)
#
# STUDY-SPECIFIC
#   num.trees = 2000 (justified by the convergence ladder; see
#   convergence_check.R / tree_noise_check.R), the pre-selection settings, and
#   the tuning grid. The DGP and design come from 01_DGP_functions.R.
#
# OUTPUT
#   data/results_raw/cond_XXX/rep_YYYY.rds        one raw list per replication
#   provenance/sessionInfo_sim.txt           written once by task 1, chunk 1
#
# RUN (via the submit scripts):  bash slurm/submit_light.sh 1 5   (and heavy analogue), etc.


library(metaforest)
library(metafor)
library(caret)
library(ranger)
library(MASS)

source("R/01_DGP_functions.R")

# cluster array: each Slurm task analyses one condition (id == array index)
task_id    <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", "1"))
conditions <- conditions[conditions$id == task_id, , drop = FALSE]


#### 
#### SIMULATION PARAMETERS ####
####


N_REPS           <- as.integer(Sys.getenv("N_REPS", "1000"))  # full run. For a quick test: N_REPS=5 Rscript R/03_Simulation.R
NUM_TREES        <- 2000       # NOTE: not used at the fit sites ( num.trees = 2000 is baked as a literal, see below). Kept for documentation
PRESELECT_REPS   <- 100
PRESELECT_CUTOFF <- 0.50
# num.trees = 2000 at all four call sites (converged for this DGP; see convergence ladder).
# Must stay a literal so preselect() can replay the stored MetaForest call.

# RANGER THREAD PINNING
# ranger does its own multithreading (C++ std::thread). It does NOT read
# OMP_NUM_THREADS. Left unset, it grabs every core it can detect on the node
# (might oversubscribe cores). We pin it to the Slurm allocation.
#
# ALL FOUR call sites inject the value as a LITERAL via bquote(). The two
# initial MetaForest() sites need this because preselect() replays the stored
# call inside the metaforest namespace, where a bare variable is out of scope.
# The two train() sites need it for the same CLASS of reason, discovered the
# hard way: caret's ModelInfo_mf()$fit rebuilds the MetaForest call with
# as.list(match.call()) and replays it via do.call(); for clustered data
# (study supplied) MetaForest -> MF_cluster does match.call() a SECOND time. A
# num.threads passed as the SYMBOL NUM_THREADS survives neither replay and every
# fold dies with error "the ... list contains fewer than 3 elements". A literal integer
# replays cleanly. Verified on one clustered cell: num.threads = 1 (literal)
# succeeds, num.threads = NUM_THREADS (symbol) fails. Hence .(NUM_THREADS) below.
NUM_THREADS <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "1"))


# REP CHUNKING
# Each array task can run only a BLOCK of the N_REPS replications, so walltime
# per task is decoupled from the full 1000. Because every rep writes its own
# file and existing files are skipped, blocks can be filled in any order /
# across separate submissions. Defaults (N_CHUNKS=1, CHUNK=1) reproduce the old
# behaviour: one task does all N_REPS reps.
#   N_CHUNKS = how many rep-blocks the 1000 reps are split into
#   CHUNK    = which block THIS task runs (1..N_CHUNKS)
# submit_light.sh / submit_heavy.sh submit the array N_CHUNKS times, once per CHUNK.
N_CHUNKS <- as.integer(Sys.getenv("N_CHUNKS", "1"))
CHUNK    <- as.integer(Sys.getenv("CHUNK",    "1"))
reps_per_chunk <- as.integer(ceiling(N_REPS / N_CHUNKS))
rep_start <- (CHUNK - 1L) * reps_per_chunk + 1L
rep_end   <- min(CHUNK * reps_per_chunk, N_REPS)
rep_ids   <- if (rep_start > N_REPS) integer(0) else seq.int(rep_start, rep_end)


#### 
#### Paths ####
####

DATA_DIR <- Sys.getenv("DATA_DIR", "data/datasets")
RAW_DIR  <- Sys.getenv("RAW_DIR",  "data/results_raw")   # benchmark overrides this to keep production data untouched
if (!dir.exists(RAW_DIR)) dir.create(RAW_DIR, recursive = TRUE)

#  provenance: R + packages + RNG (write once). For reproducibility's sake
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
#### Main simulation loop ###
####

cat(sprintf(
  "Starting simulation: %d condition(s) | chunk %d/%d -> reps %s | num.threads=%d\n",
  nrow(conditions), CHUNK, N_CHUNKS,
  if (length(rep_ids)) sprintf("%d..%d", min(rep_ids), max(rep_ids)) else "(none)",
  NUM_THREADS))

for (i in seq_len(nrow(conditions))) {
  
  cond <- conditions[i, ]
  cat(sprintf("Condition %d/%d  [k=%d, nj=%d, tau2=%.2f, rho=%.1f, %s, %s]\n",
              i, nrow(conditions), cond$k, cond$n_j, cond$tau2_total,
              cond$rho_e, cond$sparsity, cond$dep))
  
  beta_es    <- betas[[cond$sparsity]]
  beta_study <- betas[[cond$sparsity]]
  
  cond_dir_in  <- file.path(DATA_DIR, sprintf("cond_%03d", cond$id))
  cond_dir_out <- file.path(RAW_DIR,  sprintf("cond_%03d", cond$id))
  dir.create(cond_dir_out, showWarnings = FALSE)
  
  for (r in rep_ids) {
    
    out_file <- file.path(cond_dir_out, sprintf("rep_%04d.rds", r))
    if (file.exists(out_file)) next   # resumability
    
    # Analysis-side seed: deterministic per (cond, rep). The DGP seed is
    # consumed in a separate R session (02_DGP_Pregenerate.R), so no overlap.
    set.seed(cond$id * 10000L + r)
    
    # 
    # 1. Load pre-generated dataset
    # 
    ds <- readRDS(file.path(cond_dir_in, sprintf("rep_%04d.rds", r)))
    N  <- nrow(ds)
    
    # 
    # 2. Oracle benchmarks
    # 
    X_mat      <- as.matrix(ds[, paste0("X", 1:6)])
    Z_mat      <- as.matrix(ds[, paste0("Z", 1:6)])
    y_hat_oracle <- MU + as.vector(X_mat %*% beta_es) + as.vector(Z_mat %*% beta_study)
    mse_oracle <- mean((ds$y - y_hat_oracle)^2)
    var_y      <- var(ds$y) * (N - 1) / N
    r2_max     <- 1 - mse_oracle / var_y # per replication, shares var(y) with R2OOB 
    
    sum_beta2  <-sum(beta_es^2) + sum(beta_study^2)
    v_bar <- 0.07 
    r2_max_analytic <- sum_beta2 / (sum_beta2 + cond$tau2_total + v_bar)
    
    # 
    # 3. Prepare data  (study column added only for clustered conditions)
    # 
    mf_data <- data.frame(yi = ds$y, ds[, MOD_NAMES], vi = ds$v,
                          stringsAsFactors = FALSE)
    if (cond$n_j > 1) mf_data$study <- ds$study
    
    ## status tracking: pre-init model outcomes as NA (= not produced this rep) 
    r2_oob <- mse_oob <- tau2_initial <- tau2_residual <- NA_real_
    selected_weights    <- NA_character_
    final_importance    <- setNames(rep(NA_real_, 12), MOD_NAMES)
    retained_vec        <- rep(NA_integer_, 12)
    presel_prop_aligned <- rep(NA_real_, 12)
    n_retained <- NA_integer_
    fit_status <- "ok"; fit_error <- NA_character_; fit_warns <- character(0)
    
    ok <- tryCatch(withCallingHandlers({   ## wrap fitting steps 4-6
    
    # 
    # 4. Initial MetaForest  (mirrors guided example: mf_rep)
    # num.trees passed as a literal so preselect() replays the call correctly.
    # num.threads injected as a literal via bquote() for the SAME reason: it must
    # be in scope when preselect() re-evaluates the stored call. .(NUM_THREADS)
    # bakes the integer (read from the Slurm allocation) directly into the call.
    # 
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
    
    # 
    # 5. Recursive pre-selection
    #    (replays the stored MetaForest call above, inheriting num.trees = 2000
    #     and num.threads = .(NUM_THREADS), both literals -> evaluates cleanly)
    # 
    presel         <- preselect(mf_rep, replications = PRESELECT_REPS,
                                algorithm = "recursive")
    retained_names <- preselect_vars(presel, cutoff = PRESELECT_CUTOFF)
    retained_vec   <- as.integer(MOD_NAMES %in% retained_names)
    n_retained     <- length(retained_names)   
    
    presel_prop         <- colMeans(!is.na(presel$selected))
    presel_prop_aligned <- presel_prop[match(MOD_NAMES, names(presel_prop))]
    presel_prop_aligned[is.na(presel_prop_aligned)] <- 0
    
    # 
    # 6. Cross-validated final model  (mirrors guided example)
    #    num.threads MUST be a literal here too, so it is baked via eval(bquote()).
    #    caret's ModelInfo_mf()$fit rebuilds the MetaForest call with match.call()
    #    and replays it via do.call(); for clustered data MetaForest -> MF_cluster
    #    replays it a second time. A num.threads passed as the SYMBOL NUM_THREADS
    #    fails both replays ("the ... list contains fewer than 3 elements", every
    #    fold fails); a literal integer replays cleanly. This is NOT parallelising
    #    caret -- caret's fold loop stays serial. It only pins the thread count of
    #    each ranger forest caret grows, exactly as at the sites above.
    # 
    if (length(retained_names) == 0) {
      
      fit_status       <- "no_moderators_retained"  ## CHANGED from before: No grand-mean fallback (so,no pollution in perf metrcs)
      r2_oob           <- NA_real_
      mse_oob          <- NA_real_
      selected_weights <- NA_character_
      tau2_residual    <- NA_real_
      final_importance <- rep(0, 12)
      names(final_importance) <- MOD_NAMES
      
    } else {
      
      p           <- length(retained_names)
      mtry_vals   <- sort(unique(pmin(2:6, p)))
      tuning_grid <- expand.grid(whichweights  = factor(c("random", "fixed", "unif")),
                                 mtry          = mtry_vals,
                                 min.node.size = 2:6)
      
      if (cond$n_j > 1) {
        grouped_cv <- trainControl(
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
      
      final   <- mf_cv$finalModel
      r2_oob  <- final$forest$r.squared
      mse_oob <- final$forest$prediction.error
      selected_weights <- as.character(mf_cv$bestTune$whichweights)
      
      vi_retained      <- final$forest$variable.importance
      final_importance <- rep(0, 12)
      names(final_importance) <- MOD_NAMES
      for (nm in names(vi_retained)) {
        idx <- match(nm, MOD_NAMES)
        if (!is.na(idx)) final_importance[idx] <- vi_retained[nm]
      }
      
      tau2_residual <- final$rma_after$tau2
    }
    
    TRUE
    }, warning = function(w) {                                # collect warnings (e.g. REML non-convergence)
      fit_warns <<- c(fit_warns, conditionMessage(w)); invokeRestart("muffleWarning")
    }), error = function(e) { fit_error <<- conditionMessage(e); FALSE })  # hard failure -> record, do not crash
    
    # metafor signals REML non-convergence with stop(), not warning(); metaforest
    # catches it and re-signals a warning with DIFFERENT text ("... estimate initial
    # heterogeneity using metafor::rma using method ='REML'. Used DerSimonian-Laird
    # method instead."). Grepping "converge" alone can therefore NEVER trip: it was
    # FALSE for all 351,000 reps of the first run. Both patterns are matched here,
    # and fit_warns is persisted below so the messages can be classified post hoc.
    conv_warn <- any(grepl("converge|heterogeneity using metafor::rma",
                           fit_warns, ignore.case = TRUE))
    if (!isTRUE(ok)) fit_status <- "fit_error"                             
    
    # 
    # 7. Save raw per-rep result (Tier 2 post-processing happens in Results.R)
    # 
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
      preselect_prop_positive = as.numeric(presel_prop_aligned)
    )

    tmp_file <- paste0(out_file, ".tmp")   # atomic write: full file or nothing
    saveRDS(raw, tmp_file)
    file.rename(tmp_file, out_file)
    
    if (r %% 5 == 0)
      cat(sprintf("  rep %d (chunk %d/%d)\n", r, CHUNK, N_CHUNKS))
    
  }  # end replication loop
  
  cat(sprintf("Condition %d complete (chunk %d/%d).\n\n", cond$id, CHUNK, N_CHUNKS))
  
}  # end condition loop
