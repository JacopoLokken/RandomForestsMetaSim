# Purpose
#   Aggregate the raw per-rep files written by 03 into two tidy tables: a
#   condition-level table (one row per rep, carrying Tier 1 outcomes plus the
#   Tier 2 selection metrics) and a moderator-level table (one row per moderator
#   per rep). Safe to run while 03 is still working, as it only aggregates
#   conditions that already have files under data/results_raw/.
#
# TIER 2 METRICS (per rep, computed in compute_tier2_summaries)
#   selection performance against the known truth (sensitivity, specificity,
#   FDR (overall and split by ES vs Study moderators), importance rank
#   correlation, pairwise inversion rate, and the rank of the weakest true
#   moderator). "True" vs "noise" status comes from the known betas in 01.
#
# STUDY-SPECIFIC
#   All logic here reflects the design in 01_DGP_functions.R (moderator layout,
#   which betas are non-zero). Run as-is to reproduce. Nothing is
#   cluster-specific. RAW_DIR/OUT_DIR are the repo layout.
#
# OUTPUT (data/results/)
#   results_condition.rds / .csv     condition-level table (primary + CSV mirror)
#   results_moderator.rds / .csv     moderator-level table
#
# "ok"                     usable rep
# "no_moderators_retained" substantive outcome, not a defect: pre-selection kept
#                          nothing, so predictive outcomes are NA by design
# "fit_error"              the fit threw. Tier 2 metrics are NA for that rep and
#                          the message is preserved in the fit_error column of
#                          results_condition.
#
# RUN:  Rscript R/04_Results.R    (or, on the cluster, sbatch slurm/aggregate.slurm)
################################################################################

source("R/01_DGP_functions.R")

RAW_DIR <- "data/results_raw"
OUT_DIR <- "data/results"
if (!dir.exists(OUT_DIR)) dir.create(OUT_DIR, recursive = TRUE)


####
#### Helper function for tier 2 outcomes ###
####

compute_tier2_summaries <- function(mod_df) {

  ## NA-in / NA-out guard.
  ## A rep whose fit died writes retained and/or importance as all-NA (03
  ## pre-initialises both to NA and the tryCatch leaves them untouched). Such a
  ## rep carries no selection information and shouldn't be scored. The two
  ## sources fail independetly --> retained comes from pre-selection (step 5 in
  ## 03), importance from the final cross-validated forest (step 6). A rep that
  ## died in step 6 has valid classification metrics and no valid
  ## rank metrics, and is reported that way.
  ## Without this guard, all-NA retained makes (tp + fp) NA and the fdr test
  ## aborts the run, while all-NA importance silently produces ranks 1:12 in
  ## column order (rank() defaults to na.last = TRUE), i.e. fabricated rank
  ## correlations, inversion rates and weakest-moderator ranks.
  have_retained   <- !anyNA(mod_df$retained)
  have_importance <- !anyNA(mod_df$importance)

  compute_class_metrics <- function(df_sub) {
    if (!have_retained)
      return(list(sensitivity = NA_real_, specificity = NA_real_, fdr = NA_real_))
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

  ## obs_rank is the global rank over all 12 moderators. get_weakest_rank reads
  ## it, and asks "where did the weakest true moderator land?"
  ## is a question about the whole importance ordering, not about its own block.
  ## compute_inversions ranks within its subset instead, see there.
  mod_df$obs_rank <- if (have_importance) {
    rank(-mod_df$importance, ties.method = "average")
  } else {
    rep(NA_real_, nrow(mod_df))
  }
  overall <- compute_class_metrics(mod_df)
  es_sub  <- mod_df[mod_df$moderator_level == "ES",    ]
  st_sub  <- mod_df[mod_df$moderator_level == "Study", ]
  by_es   <- compute_class_metrics(es_sub)
  by_st   <- compute_class_metrics(st_sub)

  ## a fully tied importance vector (the no_moderators_retained case, all zeros)
  ## has zero variance, so spearman is undefined: report NA, do not warn 351k times lol.
  true_rank <- rank(-abs(mod_df$true_beta), ties.method = "average")
  rank_cor  <- if (have_importance &&
                   sd(mod_df$obs_rank) > 0 && sd(true_rank) > 0) {
    cor(mod_df$obs_rank, true_rank, method = "spearman")
  } else NA_real_

  ## Pairwise true-vs-noise inversions. Ranked WITHIN the subset: an inversion
  ## is an ordering question internal to the block, and within-subset average
  ## ranks preserve every <, == and > relation the global ranks would give on
  ## the same rows, so the two conventions agree here. A tie counts as half an
  ## inversion, which is what the ranks-with-ties convention implies.
  compute_inversions <- function(df_sub) {
    if (!have_importance) return(NA_real_)
    is_true  <- df_sub$true_status == "true"
    is_noise <- df_sub$true_status == "noise"
    if (!any(is_true) || !any(is_noise)) return(NA_real_)
    obs_r <- rank(-df_sub$importance, ties.method = "average")
    d <- outer(obs_r[is_noise], obs_r[is_true], "-")   # rows noise, cols true
    (sum(d < 0) + 0.5 * sum(d == 0)) / length(d)
  }

  ## Rank of the weakest true moderator. Ties at the minimum |beta| are resolved
  ## pessimistically (max), so the number is an upper bound on how well the
  ## hardest true signal was recovered.
  get_weakest_rank <- function(df_sub) {
    if (!have_importance) return(NA_real_)
    true_sub <- df_sub[df_sub$true_status == "true", ]
    if (nrow(true_sub) == 0) return(NA_real_)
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
# Rows are accumulated per CONDITION and rbind once per condition, then the
# 351 condition blocks are rbind-ed once at the end. 

cond_blocks <- vector("list", nrow(conditions))
mod_blocks  <- vector("list", nrow(conditions))

for (i in seq_len(nrow(conditions))) {

  cond <- conditions[i, ]

  ## Both moderator blocks carry the SAME beta vector by construction (01): the
  ## ES block X1-X6 is drawn per row, the Study block Z1-Z6 once per study and
  ## repeated for efficiency. Identical betas across blocks is what makes the paired ES vs
  ## Study contrast in 05 interpretable.
  true_betas_all <- rep(betas[[cond$sparsity]], 2)
  true_status    <- ifelse(true_betas_all != 0, "true", "noise")

  cond_dir <- file.path(RAW_DIR, sprintf("cond_%03d", cond$id))
  if (!dir.exists(cond_dir)) next
  files <- list.files(cond_dir, pattern = "^rep_\\d+\\.rds$", full.names = TRUE)
  if (length(files) == 0L) next

  cond_rows <- vector("list", length(files))
  mod_rows  <- vector("list", length(files))

  for (j in seq_along(files)) {
    raw <- readRDS(files[j])

    ## Same NA-in / NA-out rule as before, applied to the column that
    ## is actually written out. rank() defaults to na.last = TRUE, so an all-NA
    ## importance vector (a fit_error rep) would otherwise be stamped with ranks
    ## 1:12 in column order and look like a real ordering to anyone reading
    ## results_moderator directly.
    importance_ranks <- if (anyNA(raw$importance)) {
      rep(NA_real_, length(raw$importance))
    } else {
      rank(-raw$importance, ties.method = "average")
    }

    mod_row <- data.frame(                     # Moderator level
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
    mod_rows[[j]] <- mod_row

    tier2 <- compute_tier2_summaries(mod_row)    # Condition level, based on previoulsy defined Tier 2 helper function

    cond_rows[[j]] <- data.frame(                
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
  }

  cond_blocks[[i]] <- do.call(rbind, cond_rows)
  mod_blocks[[i]]  <- do.call(rbind, mod_rows)

  cat(sprintf("Condition %d aggregated (%d reps).\n", cond$id, length(files)))
}

cond_df <- do.call(rbind, cond_blocks)
mod_df  <- do.call(rbind, mod_blocks)


cat(sprintf("\n%d reps aggregated. Status tally:\n", nrow(cond_df)))
print(table(cond_df$status, useNA = "ifany"))


####
#### Write ###
####
saveRDS(cond_df, file.path(OUT_DIR, "results_condition.rds"))
saveRDS(mod_df,  file.path(OUT_DIR, "results_moderator.rds"))
write.csv(cond_df, file.path(OUT_DIR, "results_condition.csv"), row.names = FALSE)
write.csv(mod_df,  file.path(OUT_DIR, "results_moderator.csv"), row.names = FALSE)


