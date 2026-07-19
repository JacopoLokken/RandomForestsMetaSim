# PURPOSE
#   Read-only integrity check on completed reps. Confirms two things that a
#   coverage count cannot: that replications genuinely differ (each fits its own
#   data) and that the cross-validated weight tuning is live per rep. Fine to
#   run alongside running simulation.
#
# COLUMNS (per condition with at least one rep file, over finished reps)
#   files       : rep files on disk
#   ok          : reps with status "ok"
#   fiterr      : reps with status "fit_error" or unreadable (should be 0)
#   rnd/fix/uni : selected_weights counts among ok reps
#   uniq_r2     : distinct finite r2_oob values among ok reps
#   (status "no_moderators_retained" is a legitimate NA outcome, not an error.)
#
# WHEN NOT TO STRESS
#   fiterr = 0 everywhere (or almost everywhere)
#   uniq_r2 approximately equals ok, i.e., duplicate R2 across reps would indicate
#   degenerate replications; distinct values confirm each rep fits its own data.
#   rnd/fix/uni not collapsed into one column on most conditions, confirming the
#   tuning grid is evaluated per rep. A skew toward one scheme is expected and
#   fine; a 100% single choice would be very sus
#
# PREREQUISITE
#   Output reps must exist (run the simulation first). Reads RAW_DIR
#   (default data/results_raw). STUDY-SPECIFIC: nothing to edit for a rerun; the
#   condition grid is pulled from 01_DGP_functions.R. Not cluster-specific.
#
# RUN (interactive node preferred):
#   module load R/4.4.2-gfbf-2024a      # or your site's R module
#   Rscript weights_peek.R


RAW_DIR <- "data/results_raw"

cond_grid <- tryCatch({
  source("R/01_DGP_functions.R")
  conditions
}, error = function(e) NULL)

dirs <- list.dirs(RAW_DIR, recursive = FALSE)
dirs <- dirs[grepl("cond_\\d{3}$", dirs)]
if (length(dirs) == 0L) stop("No condition directories found in ", RAW_DIR)

cat(sprintf("%4s %-8s %3s %4s %6s %5s %4s %6s | %4s %4s %4s | %7s\n",
            "id", "spars", "nj", "rho", "tau2", "files", "ok", "fiterr",
            "rnd", "fix", "uni", "uniq_r2"))

total_fiterr <- 0L
dup_flag     <- character(0)

for (d in dirs) {
  cid <- as.integer(sub(".*cond_", "", d))
  ff  <- list.files(d, pattern = "^rep_\\d{4}\\.rds$", full.names = TRUE)
  if (length(ff) == 0L) next

  status <- character(length(ff))
  w      <- character(length(ff))
  r2     <- rep(NA_real_, length(ff))
  for (i in seq_along(ff)) {
    x <- tryCatch(readRDS(ff[i]), error = function(e) NULL)
    if (is.null(x)) { status[i] <- "read_error"; next }
    status[i] <- x$status
    w[i]      <- if (is.null(x$selected_weights)) NA_character_ else x$selected_weights
    r2[i]     <- if (is.null(x$r2_oob)) NA_real_ else x$r2_oob
  }

  ok_idx  <- status == "ok"
  n_ok    <- sum(ok_idx)
  n_nom   <- sum(status == "no_moderators_retained")
  n_err   <- sum(status == "fit_error" | status == "read_error")
  total_fiterr <- total_fiterr + n_err

  r2ok    <- r2[ok_idx & is.finite(r2)]
  uniq_r2 <- length(unique(r2ok))
  if (n_ok > 1 && uniq_r2 < n_ok) dup_flag <- c(dup_flag, sprintf("cond %d", cid))

  wt <- table(factor(w[ok_idx], levels = c("random", "fixed", "unif")))

  lab <- list(spars = "?", nj = NA, rho = NA, tau2 = NA)
  if (!is.null(cond_grid)) {
    cc <- cond_grid[cond_grid$id == cid, ]
    if (nrow(cc) == 1)
      lab <- list(spars = cc$sparsity, nj = cc$n_j,
                  rho = cc$rho_e, tau2 = cc$tau2_total)
  }

  cat(sprintf("%4d %-8s %3s %4s %6s %5d %4d %6d | %4d %4d %4d | %7d\n",
              cid, lab$spars,
              ifelse(is.na(lab$nj), "?", lab$nj),
              ifelse(is.na(lab$rho), "?", format(lab$rho)),
              ifelse(is.na(lab$tau2), "?", format(lab$tau2)),
              length(ff), n_ok, n_err,
              wt["random"], wt["fixed"], wt["unif"], uniq_r2))
}

cat("\n=== Summary ===\n")
cat(sprintf("fit_error or unreadable reps across all conditions: %d (target: 0)\n",
            total_fiterr))
if (length(dup_flag) == 0L) {
  cat("Duplicate r2_oob values within a condition: none. Reps are distinct.\n")
} else {
  cat("Conditions with duplicated r2_oob among ok reps (inspect these):\n  ",
      paste(dup_flag, collapse = ", "), "\n")
}
