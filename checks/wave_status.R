#!/usr/bin/env Rscript
# wave_status.R  -  simulation coverage / gap report with a resume command
#
# PURPOSE
#   Reports, per tier: reps done vs target, which conditions are short of the
#   current wave, real gaps below the wave target, and the exact submit command
#   to fill them. Safe to run any time, including alongside a live run.
#
# WHY THE WAVE POINTER COMES FROM A STATE FILE, NOT DISK
#   "Which wave did I last submit" cannot be read from disk. Tthe heavy tier
#   carries reps inherited from an earlier coarse run, at least in this case
#   (50 reps/chunk). Under heavy's 16 reps/chunk those inherited reps read as a high chunk, so
#   max(chunks_done) is meaningless as a pointer. The submit scripts instead
#   record the highest wave-HIGH they submit into two integer files at the
#   project root:  .wave_light_high  .wave_heavy_high
#   This script reads those for the pointer, and uses disk only for coverage
#   and gaps, which is reliable (a rep file either exists or it does not).
#
# GAP MAP
#   A rep COUNT cannot say which chunk a gap sits in, so it cannot say which
#   wave block to resume. Chunk c writes reps (c-1)*rpc+1 .. c*rpc and nothing
#   else, so resubmitting the current wave is a guaranteed no-op when the gap
#   predates it (the count never moves and the tier looks stuck). Every missing
#   rep is therefore mapped to its chunk (ceiling(rep/rpc)) and to its owning
#   block (chunks grouped in fives: 1-5, 6-10, ...), and the resume command is
#   derived from that, not from the pointer.
#
# MASKED GAPS
#   Gaps are scanned for ALL conditions, not just short ones. In the heavy tier,
#   inherited coarse-run reps land ABOVE the current wave target and still count,
#   so a condition can hold reps 1..470 plus inherited 500,550,... and report
#   done == target while carrying real gaps below it. A count check misses these,
#   so they are scanned over all ids and reported separately as MASKED.
#
# STUDY-SPECIFIC
#   heavy_ids and the two summarise_tier() calls at the bottom encode OUR tier
#   layout (light: 50 reps/chunk x 20 chunks x 4 waves; heavy: 16 x 65 x 13).
#   Adjust both for a different design or submission scheme. RAW_DIR is read
#   from the environment (default data/results_raw). Nothing here is cluster-specific.
#
# RUN from the project root:  Rscript checks/wave_status.R

RAW <- Sys.getenv("RAW_DIR", "data/results_raw")

heavy_ids <- c(43,44,45,49,50,51,52,53,54,70,71,72,76,77,78,79,80,81,
               97,98,99,103,104,105,106,107,108,124,125,126,130,131,132,133,134,135,
               151,152,153,157,158,159,160,161,162,178,179,180,184,185,186,187,188,189,
               205,206,207,211,212,213,214,215,216,232,233,234,238,239,240,241,242,243,
               259,260,261,265,266,267,268,269,270,286,287,288,292,293,294,295,296,297,
               313,314,315,319,320,321,322,323,324,340,341,342,346,347,348,349,350,351)
light_ids <- setdiff(1:351, heavy_ids)

# rep NUMBERS present, not just the count: the gap map needs the identities.
reps_present <- function(id) {
  d <- file.path(RAW, sprintf("cond_%03d", id))
  if (!dir.exists(d)) return(integer(0))
  f <- list.files(d, pattern = "^rep_[0-9]+\\.rds$")
  if (!length(f)) return(integer(0))
  as.integer(sub("^rep_0*([0-9]+)\\.rds$", "\\1", f))
}
read_state <- function(path) {
  if (!file.exists(path)) return(NA_integer_)
  v <- suppressWarnings(as.integer(readLines(path, warn = FALSE)[1]))
  if (length(v) && !is.na(v)) v else NA_integer_
}
fmt <- function(x) formatC(x, format = "d", big.mark = ",")

summarise_tier <- function(ids, reps_per_chunk, n_chunks, waves_total,
                           label, state_path, submit_script) {
  pres       <- lapply(ids, reps_present)
  done       <- vapply(pres, length, integer(1))
  total_reps <- sum(done)
  target     <- length(ids) * 1000L
  pct        <- 100 * total_reps / target
  high       <- read_state(state_path)
  
  cat(sprintf("\n== %s  (%d conditions, %d reps/chunk, %d waves) ==\n",
              label, length(ids), reps_per_chunk, waves_total))
  cat(sprintf("  reps done / target   : %s / %s  (%.1f%%)\n",
              fmt(total_reps), fmt(target), pct))
  
  # completion is by reps, never by chunk (final heavy wave caps at 1000<chunk65)
  if (min(done) >= 1000L) {
    cat("  status               : TIER COMPLETE - every condition at 1000 reps\n")
    return(invisible(list(complete = TRUE)))
  }
  
  if (is.na(high)) {
    cat(sprintf("  last wave submitted  : UNKNOWN - no state file (%s)\n", state_path))
    short1000 <- ids[done < 1000L]
    cat(sprintf("  conditions < 1000    : %d of %d\n", length(short1000), length(ids)))
    cat(sprintf("  -> seed the pointer once, then it self-maintains:\n"))
    cat(sprintf("     echo <last HIGH you submitted> > %s\n", state_path))
    return(invisible(list(complete = FALSE)))
  }
  
  wave_no    <- ceiling(high / 5)
  wtarget    <- min(high * reps_per_chunk, 1000L)   # reps expected after wave `high`
  miss       <- lapply(seq_along(ids), function(i) setdiff(seq_len(wtarget), pres[[i]]))
  n_miss     <- lengths(miss)
  gapped     <- ids[n_miss > 0]                     #real gaps below the wave target
  short      <- ids[done < wtarget]                 # not yet filled to this wave
  ahead      <- ids[done > wtarget]                 # carry inherited/extra reps
  masked     <- setdiff(gapped, short)              # at count, gapped anyway
  
  cat(sprintf("  last wave submitted  : %d %d   (wave %d of %d)   [%s]\n",
              high - 4, high, wave_no, waves_total, state_path))
  cat(sprintf("  wave-%d-%d coverage   : %d/%d conditions at >=%d reps; %d short\n",
              high - 4, high, length(ids) - length(short), length(ids),
              wtarget, length(short)))
  
  if (length(short)) {
    ord   <- order(done[match(short, ids)])
    show  <- head(short[ord], 15)
    detail<- paste(sprintf("%d(%d)", show, done[match(show, ids)]), collapse = "  ")
    more  <- if (length(short) > 15) sprintf("  (+%d more)", length(short) - 15) else ""
    cat(sprintf("  short of %d reps     : %s%s\n", wtarget, detail, more))
  } else if (!length(gapped)) {
    cat("  wave status          : all conditions filled to this wave (drained)\n")
  }
  
  if (length(masked)) {
    cat(sprintf("  MASKED GAPS          : %d conditions report >=%d reps but hold gaps\n",
                length(masked), wtarget))
    cat("                          BELOW it (inherited coarse-run reps inflate the\n")
    cat("                          count). Real, and invisible to a count check.\n")
  }
  
  # GAP MAP: missing rep -> chunk -> owning block -> resume command
  if (length(gapped)) {
    gi     <- match(gapped, ids)
    rep_of <- unlist(miss[gi])
    cond_of<- rep(gapped, n_miss[gi])
    chunk_of <- ceiling(rep_of / reps_per_chunk)
    low_of   <- 5L * ((chunk_of - 1L) %/% 5L) + 1L
    
    cat(sprintf("  missing rep files    : %d across %d conditions, in %d block(s)\n",
                length(rep_of), length(gapped), length(unique(low_of))))
    cat("      -> squeue NOT empty: these are still being written. Wait.\n")
    cat("      -> squeue IS empty: each block below is a real gap. Resume it.\n")
    cat("         A block that is not listed has NO gaps; resubmitting it is a no-op.\n")
    for (lo in sort(unique(low_of))) {
      hi    <- min(lo + 4L, n_chunks)
      sel   <- low_of == lo
      cs    <- sort(unique(cond_of[sel]))
      clist <- paste(head(cs, 12), collapse = ",")
      if (length(cs) > 12) clist <- paste0(clist, ",+", length(cs) - 12)
      cat(sprintf("         block %d-%d : %d reps, %d conds (%s)\n",
                  lo, hi, sum(sel), length(cs), clist))
      cat(sprintf("            bash %s %d %d\n", submit_script, lo, hi))
    }
  }
  
  if (length(ahead)) {
    cat(sprintf("  note                 : %d conditions carry >%d reps (inherited from the\n",
                length(ahead), wtarget))
    cat("                          earlier coarse run); expected, counts toward 1000.\n")
  }
  
  if (high >= n_chunks) {
    cat("  next command         : final wave already submitted - verify coverage above, then sbatch slurm/aggregate.slurm\n")
  } else {
    nl <- high + 1; nh <- min(nl + 4, n_chunks)
    cat(sprintf("  next command         : bash %s %d %d   (after this wave drains + squeue empty)\n",
                submit_script, nl, nh))
  }
  invisible(list(complete = FALSE))
}

cat("Wave status  (", format(Sys.time(), "%Y-%m-%d %H:%M"), ")\n", sep = "")
cat("RAW_DIR = ", normalizePath(RAW, mustWork = FALSE), "\n", sep = "")

L <- summarise_tier(light_ids, 50, 20, 4,  "LIGHT", ".wave_light_high", "slurm/submit_light.sh")
H <- summarise_tier(heavy_ids, 16, 65, 13, "HEAVY", ".wave_heavy_high", "slurm/submit_heavy.sh")

cat("\n--------------------------------------------------------------------\n")
if (isTRUE(L$complete) && isTRUE(H$complete)) {
  cat("BOTH TIERS COMPLETE. Verify coverage above, then\n")
  cat("submit aggregation:  sbatch slurm/aggregate.slurm\n")
} else {
  cat("One wave (five arrays) queued at a time. The wave pointer comes from the\n")
  cat("state file (submit scripts write it), NOT from disk, so inherited reps in\n")
  cat("the heavy tier cannot mislead it. Coverage/gaps are read from disk.\n")
}
