# Counts failed fits and warnings in the files of 03, also while the simulation runs.
# Writes to data/results/:
#   fit_status_scan.csv          one row per condition
#   fit_status_failed_reps.csv   replications without a final forest
#   fit_status_warnings.csv      distinct warnings with counts
# Run:  Rscript checks/fit_status_scan.R

RAW_DIR <- "data/results_raw"
OUT_DIR <- "data/results"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

cond_dirs <- list.files(RAW_DIR, pattern = "^cond_\\d+$", full.names = TRUE)
rows <- failed <- warns <- vector("list", length(cond_dirs))

for (i in seq_along(cond_dirs)) {
  cid  <- as.integer(sub(".*cond_", "", cond_dirs[i]))
  reps <- lapply(list.files(cond_dirs[i], pattern = "^rep_\\d+\\.rds$", full.names = TRUE), readRDS)

  d <- do.call(rbind, lapply(reps, function(raw) data.frame(
    condition_id  = cid,
    rep           = raw$rep,
    status        = raw$status,
    na_retained   = anyNA(raw$retained),     # failed before or during pre-selection
    na_importance = anyNA(raw$importance),   # failed at any step
    n_retained    = raw$n_retained,
    fit_error     = raw$fit_error,
    conv_warn     = raw$conv_warn,
    any_warn      = length(raw$fit_warns) > 0,
    r2_oob        = raw$r2_oob)))
  r2 <- d$r2_oob[!is.na(d$r2_oob)]

  rows[[i]] <- data.frame(
    condition_id    = cid,
    n_reps          = nrow(d),
    n_ok            = sum(d$status == "ok"),
    n_no_moderators = sum(d$status == "no_moderators_retained"),
    n_fit_error     = sum(d$status == "fit_error"),
    n_na_retained   = sum(d$na_retained),
    n_na_importance = sum(d$na_importance),
    n_conv_warn     = sum(d$conv_warn),
    n_warn_any      = sum(d$any_warn),
    r2_n            = length(r2),
    r2_mean         = mean(r2),
    r2_sd           = sd(r2),
    r2_mcse         = sd(r2) / sqrt(length(r2)),
    n_r2_negative   = sum(r2 < 0))
  failed[[i]] <- d[d$status != "ok", 1:7]
  warns[[i]]  <- unlist(lapply(reps, `[[`, "fit_warns"))
}

scan   <- do.call(rbind, rows)
failed <- do.call(rbind, failed)
warns  <- sort(table(unlist(warns)), decreasing = TRUE)

write.csv(scan,   file.path(OUT_DIR, "fit_status_scan.csv"), row.names = FALSE)
write.csv(failed, file.path(OUT_DIR, "fit_status_failed_reps.csv"), row.names = FALSE)
write.csv(data.frame(message = names(warns), n = as.integer(warns)),
          file.path(OUT_DIR, "fit_status_warnings.csv"), row.names = FALSE)

print(colSums(scan[c("n_reps", "n_ok", "n_no_moderators", "n_fit_error", "n_conv_warn", "n_warn_any")]))
print(scan[scan$n_fit_error > 0, c("condition_id", "n_reps", "n_fit_error")], row.names = FALSE)
print(table(failed$fit_error))
print(warns)
