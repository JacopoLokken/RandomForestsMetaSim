# PURPOSE
#   Aggregate the raw per-rep files written by 03 into two tidy tables: a
#   condition-level table (one row per rep, carrying Tier 1 outcomes plus the
#   Tier 2 selection metrics) and a moderator-level table (one row per moderator
#   per rep). Safe to run while 03 is still working: it only aggregates
#   conditions that already have files under data/results_raw/.
#
# TIER 2 METRICS (per rep, computed in compute_tier2_summaries)
#   selection performance against the known truth: sensitivity, specificity,
#   FDR (overall and split by ES vs Study moderators), importance rank
#   correlation, pairwise inversion rate, and the rank of the weakest true
#   moderator. "true" vs "noise" status comes from the known betas in 01.
#
# STUDY-SPECIFIC
#   All logic here reflects the design in 01_DGP_functions.R (moderator layout,
#   which betas are non-zero). Run as-is to reproduce; nothing is
#   cluster-specific. RAW_DIR/OUT_DIR are the repo layout.
#
# OUTPUT (data/results/)
#   results_condition.rds / .csv     condition-level table (primary + CSV mirror)
#   results_moderator.rds / .csv     moderator-level table
#
# RUN:  Rscript R/04_Results1.R    (or, on the cluster, sbatch slurm/aggregate.slurm)
################################################################################

source("R/01_DGP_functions.R")

RAW_DIR <- "data/results_raw"
OUT_DIR <- "data/results"
if (!dir.exists(OUT_DIR)) dir.create(OUT_DIR, recursive = TRUE)


####
#### Helper function for tier 2 outcomes ###
####

compute_tier2_summaries <- function(mod_df) {
  
  compute_class_metrics <- function(df_sub) {
    n_true  <- sum(df_sub$true_status == "true")
    n_noise <- sum(df_sub$true_status == "noise")
    tp <- sum(df_sub$true_status == "true"  & df_sub$retained == 1)
    fp <- sum(df_sub$true_status == "noise" & df_sub$retained == 1)
    tn <- sum(df_sub$true_status == "noise" & df_sub$retained == 0)
    sens <- if (n_true  > 0) tp / n_true  else NA_real_
    spec <- if (n_noise > 0) tn / n_noise else NA_real_
    fdr  <- if ((tp + fp) > 0) fp / (tp + fp) else NA_real_
    list(sensitivity = sens, specificity = spec, fdr = fdr)
  }
  
  mod_df$obs_rank <- rank(-mod_df$importance, ties.method = "average")
  overall <- compute_class_metrics(mod_df)
  es_sub  <- mod_df[mod_df$moderator_level == "ES",    ]
  st_sub  <- mod_df[mod_df$moderator_level == "Study", ]
  by_es   <- compute_class_metrics(es_sub)
  by_st   <- compute_class_metrics(st_sub)
  
  true_rank <- rank(-abs(mod_df$true_beta), ties.method = "average")
  rank_cor  <- cor(mod_df$obs_rank, true_rank, method = "spearman")
  
  compute_inversions <- function(df_sub) {
    true_mods  <- which(df_sub$true_status == "true")
    noise_mods <- which(df_sub$true_status == "noise")
    if (length(true_mods) == 0 || length(noise_mods) == 0) return(NA_real_)
    obs_r <- rank(-df_sub$importance, ties.method = "average")
    n_pairs <- 0; n_inv <- 0
    for (ti in true_mods) for (ni in noise_mods) {
      n_pairs <- n_pairs + 1
      if      (obs_r[ni] <  obs_r[ti]) n_inv <- n_inv + 1
      else if (obs_r[ni] == obs_r[ti]) n_inv <- n_inv + 0.5
    }
    n_inv / n_pairs
  }
  
  get_weakest_rank <- function(df_sub) {
    true_sub <- df_sub[df_sub$true_status == "true", ]
    if (nrow(true_sub) == 0) return(NA_integer_)
    weakest_beta <- min(abs(true_sub$true_beta))
    weakest_rows <- true_sub[abs(true_sub$true_beta) == weakest_beta, ]
    max(weakest_rows$obs_rank)
  }
  
  list(
    sensitivity_overall    = overall$sensitivity,
    specificity_overall    = overall$specificity,
    fdr_overall            = overall$fdr,
    sensitivity_ES         = by_es$sensitivity,
    sensitivity_Study      = by_st$sensitivity,
    specificity_ES         = by_es$specificity,
    specificity_Study      = by_st$specificity,
    fdr_ES                 = by_es$fdr,
    fdr_Study              = by_st$fdr,
    rank_correlation       = rank_cor,
    inversion_rate_overall = compute_inversions(mod_df),
    inversion_rate_ES      = compute_inversions(es_sub),
    inversion_rate_Study   = compute_inversions(st_sub),
    rank_weakest_true_ES   = get_weakest_rank(es_sub),
    rank_weakest_true_Study= get_weakest_rank(st_sub)
  )
}


####
#### Aggregate over all per-rep raw files ###
####

cond_results <- list()
mod_results  <- list()

for (i in seq_len(nrow(conditions))) {
  
  cond <- conditions[i, ]
  
  beta_es        <- betas[[cond$sparsity]]
  beta_study     <- betas[[cond$sparsity]]
  true_betas_all <- c(beta_es, beta_study)
  true_status    <- ifelse(true_betas_all != 0, "true", "noise")
  
  cond_dir <- file.path(RAW_DIR, sprintf("cond_%03d", cond$id))
  if (!dir.exists(cond_dir)) next
  files <- list.files(cond_dir, pattern = "^rep_\\d+\\.rds$", full.names = TRUE)
  
  for (f in files) {
    raw <- readRDS(f)
    
    importance_ranks <- rank(-raw$importance, ties.method = "average")
    
    mod_row <- data.frame(
      condition_id            = cond$id,
      rep                     = raw$rep,
      status                  = raw$status,   
      tau2_total              = cond$tau2_total,
      k                       = cond$k,
      n_j                     = cond$n_j,
      rho_e                   = cond$rho_e,
      sparsity                = cond$sparsity,
      dep_structure           = cond$dep,
      moderator_name          = MOD_NAMES,
      moderator_level         = MOD_LEVELS,
      true_beta               = true_betas_all,
      true_status             = true_status,
      importance              = raw$importance,
      retained                = raw$retained,
      preselect_prop_positive = raw$preselect_prop_positive,
      importance_rank         = as.numeric(importance_ranks),
      stringsAsFactors        = FALSE
    )
    mod_results[[length(mod_results) + 1L]] <- mod_row
    
    tier2 <- compute_tier2_summaries(mod_row)
    
    cond_row <- data.frame(
      condition_id            = cond$id,
      rep                     = raw$rep,
      status                  = raw$status,        
      n_retained              = raw$n_retained,     
      conv_warn               = raw$conv_warn,      
      fit_error               = raw$fit_error,      
      tau2_total              = cond$tau2_total,
      k                       = cond$k,
      n_j                     = cond$n_j,
      rho_e                   = cond$rho_e,
      sparsity                = cond$sparsity,
      dep_structure           = cond$dep,
      r2_oob                  = raw$r2_oob,
      mse_oob                 = raw$mse_oob,
      var_y                   = raw$var_y,
      r2_max                  = raw$r2_max,
      r2_max_analytic         = raw$r2_max_analytic,
      mse_oracle              = raw$mse_oracle,
      tau2_initial            = raw$tau2_initial,
      tau2_residual           = raw$tau2_residual,
      selected_weights        = raw$selected_weights,
      sensitivity_overall     = tier2$sensitivity_overall,
      specificity_overall     = tier2$specificity_overall,
      fdr_overall             = tier2$fdr_overall,
      sensitivity_ES          = tier2$sensitivity_ES,
      sensitivity_Study       = tier2$sensitivity_Study,
      specificity_ES          = tier2$specificity_ES,
      specificity_Study       = tier2$specificity_Study,
      fdr_ES                  = tier2$fdr_ES,
      fdr_Study               = tier2$fdr_Study,
      rank_correlation        = tier2$rank_correlation,
      inversion_rate_overall  = tier2$inversion_rate_overall,
      inversion_rate_ES       = tier2$inversion_rate_ES,
      inversion_rate_Study    = tier2$inversion_rate_Study,
      rank_weakest_true_ES    = tier2$rank_weakest_true_ES,
      rank_weakest_true_Study = tier2$rank_weakest_true_Study,
      stringsAsFactors        = FALSE
    )
    cond_results[[length(cond_results) + 1L]] <- cond_row
  }
  
  cat(sprintf("Condition %d aggregated (%d reps).\n", cond$id, length(files)))
}

cond_df <- do.call(rbind, cond_results)
mod_df  <- do.call(rbind, mod_results)

# Primary RDS, Mirror: CSV (it's only aggregated measures anyhoo)
saveRDS(cond_df, file.path(OUT_DIR, "results_condition.rds"))
saveRDS(mod_df,  file.path(OUT_DIR, "results_moderator.rds"))
write.csv(cond_df, file.path(OUT_DIR, "results_condition.csv"), row.names = FALSE)
write.csv(mod_df,  file.path(OUT_DIR, "results_moderator.csv"), row.names = FALSE)

cat("Aggregation complete.\n")
