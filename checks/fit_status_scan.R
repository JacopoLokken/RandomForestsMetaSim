# PURPOSE
#   Fast triage of the raw per-rep files: how many reps produced a usable fit,
#   how many died, and where. Answers the question the aggregation crash raises
#   ("how much of the run is affected") without running the aggregation.
#
# REASON
#   03 pre-initialises every model outcome to NA and catches fit errors, so a
#   failed rep still writes a complete, well-formed file. The failure is only
#   visible in status / fit_error and in all-NA importance and retained vectors.
#   Two failure points matter and are reported separately:
#     retained NA    -> died at or before recursive pre-selection (step 5)
#     importance NA  -> died in the cross-validated final fit (step 6)
#   A rep can have valid retained and NA importance. Classification metrics are
#   then still valid, rank metrics are not.
#
# INTERIM LOOKS (added 2026-09-15). This script is the wave-time instrument, so it
#   also carries the diagnostics that must surface during the run rather than at
#   aggregation. It works on PARTIAL coverage and needs no aggregation pass.
#     LOOK 1  n_fit_error        - expect a RISE on the old 0.092 percent baseline.
#                                  Weaker signal pushes importances together, so
#                                  preselect ties (244 of the old 322 failures) get
#                                  likelier. TRIGGER: above ~1 to 2 percent pooled, or
#                                  ANY failure outside the nine k=20, n_j=1 cells.
#     LOOK 2  n_no_moderators    - NEVER fired in 351,000 old reps. Plausibly fires now
#                                  with the weakest true slope at 0.036. A modest rate
#                                  is a RESULT; a large one changes what selection can
#                                  say at all.
#     LOOK 3  n_conv_warn        - the REML fallback rate, observable for the FIRST time
#                                  (03:310 grep widened, 03:323 persists fit_warns).
#                                  Expect a RISE: the intercept-only rma now sees
#                                  marginal heterogeneity near 0.06 + tau2 instead of
#                                  1.9 + tau2, so tau2_hat sits near the zero boundary.
#     LOOK 4  n_r2_negative      - how widespread the negative OOB R2 is. cond 111
#                                  measured -0.209. This decides whether the predictive
#                                  outcome keeps resolution.
#     LOOK 5  r2_sd / r2_mcse    - compare against the OLD run's per-condition SD in
#                                  its own results_condition.csv. Confirms or
#                                  refutes the ~10 percent MCSE estimate, and decides
#                                  whether more reps or the parked common-random-numbers
#                                  option come back (DECISIONS J3, J4).
#   These are OPERATIONAL DIAGNOSTICS, not inferential. Every reported estimate comes
#   from the complete run (DECISIONS J5).
#
# STUDY-SPECIFIC
#   Only the raw file layout (data/results_raw/cond_XXX/rep_NNNN.rds) and the
#   field names written by 03. Nothing cluster-specific.
#
# OUTPUT
#   Console tally, plus, in data/results/:
#     fit_status_scan.csv         one row per condition (all looks above)
#     fit_status_failed_reps.csv  one row per failed rep, when any exist
#     fit_status_warnings.csv     distinct warning texts with counts, when any exist
#
# RUN
#   Rscript checks/fit_status_scan.R      (from the project root)
################################################################################

RAW_DIR <- "data/results_raw"
OUT_DIR <- "data/results"
if (!dir.exists(OUT_DIR)) dir.create(OUT_DIR, recursive = TRUE)

cond_dirs <- sort(list.dirs(RAW_DIR, recursive = FALSE, full.names = TRUE))
cond_dirs <- cond_dirs[grepl("cond_\\d+$", cond_dirs)]
if (length(cond_dirs) == 0) stop("no condition directories under ", RAW_DIR)

rows      <- vector("list", length(cond_dirs))
bad_reps  <- list()
statuses  <- character(0)
warn_msgs <- character(0)   # every warning text seen, for the distinct-message tally

for (i in seq_along(cond_dirs)) {

  d     <- cond_dirs[i]
  cid   <- as.integer(sub(".*cond_", "", d))
  files <- list.files(d, pattern = "^rep_\\d+\\.rds$", full.names = TRUE)

  n_ok <- n_nomod <- n_err <- 0L
  n_na_ret <- n_na_imp <- 0L
  n_conv <- n_warn <- 0L
  r2_vec <- numeric(0)

  for (f in files) {
    raw <- readRDS(f)

    st       <- if (is.null(raw$status)) NA_character_ else raw$status
    statuses <- c(statuses, st)
    na_ret   <- anyNA(raw$retained)
    na_imp   <- anyNA(raw$importance)

    ## LOOK 3. conv_warn is meaningful only from the 2026-09-15 fix onward; fit_warns
    ## is NULL in any file written before it, so both are read defensively.
    if (isTRUE(raw$conv_warn)) n_conv <- n_conv + 1L
    fw <- if (is.null(raw$fit_warns)) character(0) else as.character(raw$fit_warns)
    if (length(fw) > 0) {
      n_warn    <- n_warn + 1L
      warn_msgs <- c(warn_msgs, fw)
    }

    ## LOOKS 4 and 5. r2_oob is NA on a failed rep, so failures drop out rather than
    ## being counted as zeros.
    r2_vec <- c(r2_vec, if (is.null(raw$r2_oob)) NA_real_ else raw$r2_oob)

    if      (identical(st, "ok"))                     n_ok    <- n_ok    + 1L
    else if (identical(st, "no_moderators_retained")) n_nomod <- n_nomod + 1L
    else                                              n_err   <- n_err   + 1L

    if (na_ret) n_na_ret <- n_na_ret + 1L
    if (na_imp) n_na_imp <- n_na_imp + 1L

    if (na_ret || na_imp || !identical(st, "ok")) {
      bad_reps[[length(bad_reps) + 1L]] <- data.frame(
        condition_id   = cid,
        rep            = if (is.null(raw$rep)) NA_integer_ else raw$rep,
        status         = st,
        na_retained    = na_ret,
        na_importance  = na_imp,
        n_retained     = if (is.null(raw$n_retained)) NA_integer_ else raw$n_retained,
        fit_error      = if (is.null(raw$fit_error)) NA_character_ else raw$fit_error,
        stringsAsFactors = FALSE
      )
    }
  }

  r2_ok <- r2_vec[!is.na(r2_vec)]
  r2_n  <- length(r2_ok)

  rows[[i]] <- data.frame(
    condition_id           = cid,
    n_reps                 = length(files),
    n_ok                   = n_ok,
    n_no_moderators        = n_nomod,
    n_fit_error            = n_err,
    n_na_retained          = n_na_ret,
    n_na_importance        = n_na_imp,
    n_conv_warn            = n_conv,
    n_warn_any             = n_warn,
    r2_n                   = r2_n,
    r2_mean                = if (r2_n > 0) mean(r2_ok) else NA_real_,
    r2_sd                  = if (r2_n > 1) sd(r2_ok)   else NA_real_,
    r2_mcse                = if (r2_n > 1) sd(r2_ok) / sqrt(r2_n) else NA_real_,
    n_r2_negative          = sum(r2_ok < 0),
    stringsAsFactors       = FALSE
  )

  if (i %% 25 == 0) cat(sprintf("scanned %d / %d conditions\n", i, length(cond_dirs)))
}

scan <- do.call(rbind, rows)
write.csv(scan, file.path(OUT_DIR, "fit_status_scan.csv"), row.names = FALSE)

cat("\n================ FIT STATUS SCAN ================\n")
cat(sprintf("conditions scanned      : %d\n", nrow(scan)))
cat(sprintf("reps scanned            : %d\n", sum(scan$n_reps)))
cat("\nstatus tally:\n"); print(table(statuses, useNA = "ifany"))
cat(sprintf("\nreps with NA retained   : %d  (crash source, tier 2 unscoreable)\n",
            sum(scan$n_na_retained)))
cat(sprintf("reps with NA importance : %d  (rank metrics unscoreable)\n",
            sum(scan$n_na_importance)))

n_scanned <- sum(scan$n_reps)
cat(sprintf("\nfit_error rate          : %.4f percent  (LOOK 1; old run 0.092 percent,\n",
            100 * sum(scan$n_fit_error) / max(n_scanned, 1)))
cat("                          confined to the nine k=20 n_j=1 cells. TRIGGER: above\n")
cat("                          1 to 2 percent, or ANY failure outside that block.)\n")

cat("\n---------------- LOOK 3: REML fallback ----------------\n")
cat(sprintf("reps with conv_warn TRUE: %d  (%.4f percent)\n",
            sum(scan$n_conv_warn), 100 * sum(scan$n_conv_warn) / max(n_scanned, 1)))
cat(sprintf("reps with any warning   : %d\n", sum(scan$n_warn_any)))
if (length(warn_msgs) > 0) {
  wt <- sort(table(warn_msgs), decreasing = TRUE)
  cat("\ndistinct warning messages:\n")
  print(wt)
  write.csv(data.frame(message = names(wt), n = as.integer(wt)),
            file.path(OUT_DIR, "fit_status_warnings.csv"), row.names = FALSE)
  cat(sprintf("\nwritten to %s\n", file.path(OUT_DIR, "fit_status_warnings.csv")))
} else {
  cat("\nNo warning texts captured. If conv_warn is also zero, CHECK THAT THE FOX COPY\n")
  cat("of R/03_Simulation.R carries the 2026-09-15 fix (:310 widened grep, :323\n")
  cat("fit_warns persisted) before reading zero as a result. The old run's zero was an\n")
  cat("artefact of a grep that could never match.\n")
}

cat("\n------------ LOOKS 4 and 5: predictive outcome ------------\n")
est <- scan[scan$r2_n > 1, ]
if (nrow(est) > 0) {
  cat(sprintf("conditions with an estimate : %d\n", nrow(est)))
  cat(sprintf("mean r2_oob across conditions: %.4f  (range %.4f to %.4f)\n",
              mean(est$r2_mean), min(est$r2_mean), max(est$r2_mean)))
  cat(sprintf("conditions with NEGATIVE mean r2_oob: %d of %d  (%.1f percent)\n",
              sum(est$r2_mean < 0), nrow(est),
              100 * sum(est$r2_mean < 0) / nrow(est)))
  cat(sprintf("per-condition SD of r2_oob   : median %.4f  (range %.4f to %.4f)\n",
              median(est$r2_sd), min(est$r2_sd), max(est$r2_sd)))
  cat(sprintf("per-condition MCSE           : median %.5f  (max %.5f)\n",
              median(est$r2_mcse), max(est$r2_mcse)))
  cat("\nLOOK 5 comparison: the OLD run's worst cell (111) was sd_r2=0.1453 at n=1000,\n")
  cat("mcse=0.00459. About 10 percent wider is expected and fine; far more than that\n")
  cat("reopens DECISIONS J3 and J4 (more reps, or the parked pairing option).\n")
  cat("NOTE: SD here is inflated while coverage is partial. Read it once a wave is in.\n")
} else {
  cat("no condition yet has more than one scoreable rep\n")
}

worst <- scan[scan$n_fit_error > 0 | scan$n_na_retained > 0 | scan$n_na_importance > 0, ]
if (nrow(worst) > 0) {
  worst <- worst[order(-worst$n_fit_error, -worst$n_na_importance), ]
  cat("\nconditions with any failure (worst first):\n")
  ## narrow selection: the full row is 15 columns wide now and wraps in a terminal
  print(head(worst[, c("condition_id", "n_reps", "n_fit_error", "n_no_moderators",
                       "n_na_retained", "n_na_importance", "n_conv_warn")], 25),
        row.names = FALSE)
}

if (length(bad_reps) > 0) {
  bad <- do.call(rbind, bad_reps)
  write.csv(bad, file.path(OUT_DIR, "fit_status_failed_reps.csv"), row.names = FALSE)
  cat(sprintf("\n%d failed reps listed in %s\n",
              nrow(bad), file.path(OUT_DIR, "fit_status_failed_reps.csv")))
  msgs <- bad$fit_error[!is.na(bad$fit_error)]
  if (length(msgs) > 0) {
    cat("\ndistinct error messages:\n")
    print(sort(table(msgs), decreasing = TRUE))
  }
}

cat("\nper-condition detail in ", file.path(OUT_DIR, "fit_status_scan.csv"), "\n", sep = "")
