# Progress of the simulation on the cluster: replications done, missing replications, and
# the submit command that fills them. Safe to run while jobs are running.
# The last submitted wave is read from .wave_light_high and .wave_heavy_high, which the
# submit scripts write. If jobs are still queued, missing replications may just not be done yet.
# Run from the project root:  Rscript checks/wave_status.R

RAW <- Sys.getenv("RAW_DIR", "data/results_raw")

heavy_ids <- c(43,44,45,49,50,51,52,53,54,70,71,72,76,77,78,79,80,81,
               97,98,99,103,104,105,106,107,108,124,125,126,130,131,132,133,134,135,
               151,152,153,157,158,159,160,161,162,178,179,180,184,185,186,187,188,189,
               205,206,207,211,212,213,214,215,216,232,233,234,238,239,240,241,242,243,
               259,260,261,265,266,267,268,269,270,286,287,288,292,293,294,295,296,297,
               313,314,315,319,320,321,322,323,324,340,341,342,346,347,348,349,350,351)
light_ids <- setdiff(1:351, heavy_ids)

reps_present <- function(id) {
  f <- list.files(file.path(RAW, sprintf("cond_%03d", id)), pattern = "^rep_[0-9]+\\.rds$")
  as.integer(gsub("[^0-9]", "", f))
}

tier_status <- function(label, ids, reps_per_chunk, n_chunks, state_file, submit_script) {
  present <- lapply(ids, reps_present)
  cat(sprintf("\n%s: %d of %d replications done\n", label, sum(lengths(present)), length(ids) * 1000L))
  if (all(lengths(present) >= 1000L)) return(invisible())

  if (!file.exists(state_file)) {
    cat("  no", state_file, "found: no wave submitted yet\n")
    return(invisible())
  }
  high <- as.integer(readLines(state_file, warn = FALSE)[1])
  cat(sprintf("  last wave submitted: chunks %d to %d\n", high - 4L, high))

  # Missing replications up to that wave, by block of five chunks
  expected <- seq_len(min(high * reps_per_chunk, 1000L))
  missing  <- lapply(present, function(p) setdiff(expected, p))
  chunk    <- ceiling(unlist(missing) / reps_per_chunk)
  low      <- 5L * ((chunk - 1L) %/% 5L) + 1L
  for (lo in sort(unique(low)))
    cat(sprintf("  %d replications missing: bash %s %d %d\n",
                sum(low == lo), submit_script, lo, min(lo + 4L, n_chunks)))

  if (high < n_chunks)
    cat(sprintf("  next wave: bash %s %d %d\n", submit_script, high + 1L, min(high + 5L, n_chunks)))
}

tier_status("LIGHT", light_ids, 50, 20, ".wave_light_high", "slurm/submit_light.sh")
tier_status("HEAVY", heavy_ids, 16, 65, ".wave_heavy_high", "slurm/submit_heavy.sh")
