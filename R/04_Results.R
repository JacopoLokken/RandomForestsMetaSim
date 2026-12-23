# Combines the files of 03 into two tables, written to data/results/ as .rds and .csv:
#   results_condition   one row per replication, with the prediction and selection measures
#   results_moderator   one row per moderator per replication
# Run after 03:  Rscript R/04_Results.R  (on the cluster: sbatch slurm/aggregate.slurm)
#
# status: "ok"; "no_moderators_retained" = pre-selection kept nothing, so there is no
# prediction outcome; "fit_error" = the fit failed, message in fit_error.

source("R/01_DGP_functions.R")

RAW_DIR <- "data/results_raw"
OUT_DIR <- "data/results"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)


####
#### Selection measures of one replication ####
####

# Measures are NA when the fit failed before retained or importance was available
selection_measures <- function(mod_df) {

  have_retained   <- !anyNA(mod_df$retained)
  have_importance <- !anyNA(mod_df$importance)

  # Sensitivity, specificity and false discovery rate (undefined when nothing is retained)
  class_metrics <- function(d) {
    if (!have_retained) return(list(sens = NA_real_, spec = NA_real_, fdr = NA_real_))
    true <- d$true_status == "true"
    kept <- d$retained == 1
    list(sens = sum(true & kept) / sum(true),
         spec = sum(!true & !kept) / sum(!true),
         fdr  = if (any(kept)) sum(!true & kept) / sum(kept) else NA_real_)
  }

  # Share of true-noise pairs in which the noise moderator ranks higher; a tie counts half
  inversions <- function(d) {
    if (!have_importance) return(NA_real_)
    true  <- d$true_status == "true"
    ranks <- rank(-d$importance)
    diffs <- outer(ranks[!true], ranks[true], "-")
    (sum(diffs < 0) + 0.5 * sum(diffs == 0)) / length(diffs)
  }

  # Rank among all 12 moderators of the weakest true one in d (the lowest rank if several)
  weakest_rank <- function(d) {
    d <- d[d$true_status == "true", ]
    max(d$importance_rank[abs(d$true_beta) == min(abs(d$true_beta))])
  }

  # Undefined when all importances are equal
  rank_cor <- if (have_importance && sd(mod_df$importance_rank) > 0) {
    cor(mod_df$importance_rank, rank(-abs(mod_df$true_beta)), method = "spearman")
  } else NA_real_

  es      <- mod_df[mod_df$moderator_level == "ES", ]
  study   <- mod_df[mod_df$moderator_level == "Study", ]
  m_all   <- class_metrics(mod_df)
  m_es    <- class_metrics(es)
  m_study <- class_metrics(study)

  list(
    sensitivity_overall     = m_all$sens,
    specificity_overall     = m_all$spec,
    fdr_overall             = m_all$fdr,
    sensitivity_ES          = m_es$sens,
    sensitivity_Study       = m_study$sens,
    specificity_ES          = m_es$spec,
    specificity_Study       = m_study$spec,
    fdr_ES                  = m_es$fdr,
    fdr_Study               = m_study$fdr,
    rank_correlation        = rank_cor,
    inversion_rate_overall  = inversions(mod_df),
    inversion_rate_ES       = inversions(es),
    inversion_rate_Study    = inversions(study),
    rank_weakest_true_ES    = weakest_rank(es),
    rank_weakest_true_Study = weakest_rank(study)
  )
}


####
#### Combine all replications ####
####

cond_blocks <- vector("list", nrow(conditions))
mod_blocks  <- vector("list", nrow(conditions))

for (i in seq_len(nrow(conditions))) {

  cond  <- conditions[i, ]
  files <- list.files(file.path(RAW_DIR, sprintf("cond_%03d", cond$id)),
                      pattern = "^rep_\\d+\\.rds$", full.names = TRUE)
  if (length(files) == 0L) next

  true_beta <- rep(betas[[cond$sparsity]], 2)   # same coefficients in both blocks

  cond_rows <- vector("list", length(files))
  mod_rows  <- vector("list", length(files))

  for (j in seq_along(files)) {
    raw <- readRDS(files[j])

    # One row per moderator
    mod_rows[[j]] <- data.frame(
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
      true_beta               = true_beta,
      true_status             = ifelse(true_beta != 0, "true", "noise"),
      importance              = raw$importance,
      retained                = raw$retained,
      preselect_prop_positive = raw$preselect_prop_positive,
      importance_rank         = rank(-raw$importance, na.last = "keep")
    )

    # One row per replication
    cond_rows[[j]] <- data.frame(
      condition_id     = cond$id,
      rep              = raw$rep,
      status           = raw$status,
      n_retained       = raw$n_retained,
      conv_warn        = raw$conv_warn,
      fit_error        = raw$fit_error,
      tau2_total       = cond$tau2_total,
      k                = cond$k,
      n_j              = cond$n_j,
      rho_e            = cond$rho_e,
      sparsity         = cond$sparsity,
      dep_structure    = cond$dep,
      r2_oob           = raw$r2_oob,
      mse_oob          = raw$mse_oob,
      var_y            = raw$var_y,
      r2_max           = raw$r2_max,
      r2_max_analytic  = raw$r2_max_analytic,
      mse_oracle       = raw$mse_oracle,
      tau2_initial     = raw$tau2_initial,
      tau2_residual    = raw$tau2_residual,
      selected_weights = raw$selected_weights,
      selection_measures(mod_rows[[j]])
    )
  }

  cond_blocks[[i]] <- do.call(rbind, cond_rows)
  mod_blocks[[i]]  <- do.call(rbind, mod_rows)
}

cond_df <- do.call(rbind, cond_blocks)
mod_df  <- do.call(rbind, mod_blocks)
print(table(cond_df$status))

saveRDS(cond_df, file.path(OUT_DIR, "results_condition.rds"))
saveRDS(mod_df,  file.path(OUT_DIR, "results_moderator.rds"))
write.csv(cond_df, file.path(OUT_DIR, "results_condition.csv"), row.names = FALSE)
write.csv(mod_df,  file.path(OUT_DIR, "results_moderator.csv"), row.names = FALSE)
