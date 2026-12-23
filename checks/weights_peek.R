# Checks the finished replications of each condition: failed fits, weights chosen by
# cross-validation, and whether every replication gave a different R2.
# uniq_r2 should equal ok, and fit_error should be 0 or close to it.
# Run:  Rscript checks/weights_peek.R

RAW_DIR <- "data/results_raw"

dirs <- list.files(RAW_DIR, pattern = "^cond_\\d{3}$", full.names = TRUE)

out <- do.call(rbind, lapply(dirs, function(d) {
  reps <- lapply(list.files(d, pattern = "^rep_\\d{4}\\.rds$", full.names = TRUE), readRDS)
  if (length(reps) == 0L) return(NULL)
  status  <- sapply(reps, `[[`, "status")
  weights <- sapply(reps, `[[`, "selected_weights")
  r2      <- sapply(reps, `[[`, "r2_oob")[status == "ok"]
  data.frame(condition_id = as.integer(sub(".*cond_", "", d)),
             files     = length(reps),
             ok        = sum(status == "ok"),
             fit_error = sum(status == "fit_error"),
             random    = sum(weights == "random", na.rm = TRUE),
             fixed     = sum(weights == "fixed",  na.rm = TRUE),
             unif      = sum(weights == "unif",   na.rm = TRUE),
             uniq_r2   = length(unique(r2)))
}))
print(out, row.names = FALSE)
