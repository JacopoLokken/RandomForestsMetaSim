# Run from the project root. Reads the tables written by R/04_Results.R.
cond <- read.csv("data/results/results_condition.csv")
mod  <- read.csv("data/results/results_moderator.csv")

str(mod)
str(cond)

###
### Convergence, coverage, design recovery ####
###

fails <- cond[cond$status == "fit_error", ]
nrow (fails)
length(unique(fails$condition_id))
table(fails$fit_error) # Actual error messages

design <- unique(cond[c("condition_id","tau2_total","k","n_j","rho_e","sparsity","dep_structure")])
hit <- design[design$condition_id %in% unique(fails$condition_id), ]
sapply(hit, function(x) length(unique(x))) 
sum(design$n_j == 1 & design$k == 20)    
table(table(cond$condition_id)) # Coolio


ok <-cond[cond$status == "ok", ]
## same six betas go to both blocks (02_DGP_Pregenerate.R, each contributes beta^2)
expl <- c(sparse   = 2 * sum(c(0.144, 0.09, 0.0, 0.0, 0.0, 0.0)^2),
          moderate = 2 * sum(c(0.144, 0.09, 0.036, 0.0, 0.0, 0.0)^2),
          dense    = 2 * sum(c(0.144, 0.09, 0.036, 0.036, 0.0, 0.0)^2))
ok$expl <- expl[ok$sparsity]

# Sampling variance
# E[MSEoracle] = residual heteogeneity + E[v]
round(tapply(ok$mse_oracle - ok$tau2_total, ok$tau2_total, mean), 5)   # target 0.07

# Fixed part
round(tapply(ok$var_y - ok$mse_oracle, ok$sparsity, mean), 3)   

# Estimator's conventions
round(tapply(ok$var_y - ok$expl - ok$tau2_total, list(ok$n_j, ok$k), mean), 3)   # target 0.07
# var_y is a sample stat. Clustered observation deflate a variance computed about an estimated mean.


# Heterogeneity levels
d <- tapply(ok$tau2_initial - ok$expl - ok$tau2_total, ok$k, mean)
round(d, 3)
round(d * as.numeric(names(d)), 3)      # constant --> bias is O(1/k)

####
#### PREDICTION: R2_OOB (Results 3.1) ####
####
## Input: ok (replications with status "ok") and design (one row per condition), both built above.
## Objects read later by name:
## pooled, contr, contrV, m_rob, m_pct_rob, m_int_rob, mVd_rob, mVd_int_rob.
library(metafor)   # rma() and robust(); robust(clubSandwich = TRUE) also needs clubSandwich installed

cellvars <- c("k", "n_j", "tau2_total", "sparsity")   # a cell = one combination of the non-focal factors
rnd <- function(d, k = 4) { num <- sapply(d, is.numeric); d[num] <- round(d[num], k); d }
tab_by <- function(d, by, f) {                         # summary f applied to each group of rows, one row per group
  out <- do.call(rbind, lapply(split(d, d[by], drop = TRUE),
                               function(x) data.frame(x[1, by, drop = FALSE], t(f(x)))))
  rownames(out) <- NULL
  rnd(out)
}

####
#### 1. One row per condition: R2_OOB summarised over its replications ####
####
## mean and replication SD of R2_OOB; MCSE of the mean (SD / sqrt(n)); MCSE of log SD with the
## fourth-moment correction (Appendix MCSE); population R2 (fixed by design, no Monte Carlo error);
## RMSE around it; mean MSE_OOB and mean dataset variance V* (var_y) for the error-vs-scale split.
stopifnot(!anyNA(ok$r2_oob), !anyNA(ok$mse_oob), !anyNA(ok$var_y))
pooled <- do.call(rbind, lapply(split(ok, ok$condition_id), function(d) {
  z  <- d$r2_oob; n <- length(z); s <- sd(z)
  m4 <- mean((z - mean(z))^4)
  data.frame(condition_id = d$condition_id[1], n = n,
             mean    = mean(z),
             sd      = s,
             mcse    = s / sqrt(n),
             se_lsd  = sqrt((m4 - (n - 3) / (n - 1) * s^4) / n) / (2 * s^2),
             r2_pop  = d$r2_max_analytic[1],
             rmse    = sqrt(mean((z - d$r2_max_analytic[1])^2)),
             mse_oob = mean(d$mse_oob),
             var_y   = mean(d$var_y))
}))
pooled <- merge(pooled, design, by = "condition_id")
pooled$bias <- pooled$mean - pooled$r2_pop                          # 
write.csv(pooled, "data/results/prediction_by_condition.csv", row.names = FALSE) # supplement: every condition RMSE and Bias 

####
#### 2. Matched contrasts: each condition at rho_e = 0.2, 0.5, 0.8 against its rho_e = 0 twin ####
####
## The twin shares k, n_j, tau2_total and sparsity, so only rho_e differs. 81 cells x 3 doses = 243 rows.
## n_j = 1 has no twin (rho_e = 0 by construction) and drops out here.
ref <- pooled[pooled$rho_e == 0 & pooled$n_j > 1,
              c(cellvars, "mean", "mcse", "sd", "se_lsd", "mse_oob", "var_y")]
names(ref) <- c(cellvars, "mean0", "mcse0", "sd0", "se_lsd0", "mse0", "v0")
at_dose <- pooled[pooled$rho_e > 0,
                  c(cellvars, "rho_e", "r2_pop", "mean", "mcse", "sd", "se_lsd", "mse_oob", "var_y")]
contr <- merge(at_dose, ref, by = cellvars)
stopifnot(nrow(ref) == 81, nrow(contr) == 243)

contr$cell    <- interaction(contr[cellvars], drop = TRUE)   # cluster for the CR2 standard errors
contr$est     <- contr$mean - contr$mean0                     # change in mean R2_OOB
contr$se      <- sqrt(contr$mcse^2 + contr$mcse0^2)           # the two members come from independent replications
contr$est_pct <- 100 * contr$est / contr$r2_pop               # same change, % of R2_pop (equal in a pair)
contr$se_pct  <- 100 * contr$se  / contr$r2_pop

## Stability contrast on the same 243 rows: log ratio of replication SDs
contrV <- contr[c(cellvars, "rho_e", "cell", "sd", "sd0")]
contrV$est <- log(contr$sd) - log(contr$sd0)
contrV$se  <- sqrt(contr$se_lsd^2 + contr$se_lsd0^2)

####
#### 3. Pooled models: fixed-effect inverse-variance regression of the contrasts, CR2 by cell ####
####
## Base cell = first level of each factor: rho_e = 0.2, n_j = 3, tau2_total = 0.01, k = 20, dense.
## add_f: factor effects equal across doses. int_f: n_j and tau2_total effects may differ by dose.
add_f <- ~ factor(rho_e) + factor(n_j) + factor(tau2_total) + factor(k) + factor(sparsity)
int_f <- ~ factor(rho_e) * factor(n_j) + factor(rho_e) * factor(tau2_total) + factor(k) + factor(sparsity)

## 3a. Mean of R2_OOB: in R2 points (m) and in % of R2_pop (m_pct)
m         <- rma(est, sei = se, mods = add_f, data = contr, method = "FE")
m_rob     <- robust(m, cluster = contr$cell, clubSandwich = TRUE)
m_pct     <- rma(est_pct, sei = se_pct, mods = add_f, data = contr, method = "FE")
m_pct_rob <- robust(m_pct, cluster = contr$cell, clubSandwich = TRUE)
m_int     <- rma(est, sei = se, mods = int_f, data = contr, method = "FE")
m_int_rob <- robust(m_int, cluster = contr$cell, clubSandwich = TRUE)
m_rob
m_pct_rob
m_int_rob
anova(m_int_rob, btt = ":factor\\(n_j\\)")          # joint test: does the n_j modulation differ by dose?
anova(m_int_rob, btt = ":factor\\(tau2_total\\)")   # same for tau2_total

## 3b. Stability: log SD ratio; exp(coefficient) multiplies the SD ratio
mVd         <- rma(est, sei = se, mods = add_f, data = contrV, method = "FE")
mVd_rob     <- robust(mVd, cluster = contrV$cell, clubSandwich = TRUE)
mVd_int     <- rma(est, sei = se, mods = int_f, data = contrV, method = "FE")
mVd_int_rob <- robust(mVd_int, cluster = contrV$cell, clubSandwich = TRUE)
mVd_rob
mVd_int_rob
round(exp(cbind(ratio = mVd_rob$beta[, 1],     lo = mVd_rob$ci.lb,     hi = mVd_rob$ci.ub)), 4)
round(exp(cbind(ratio = mVd_int_rob$beta[, 1], lo = mVd_int_rob$ci.lb, hi = mVd_int_rob$ci.ub)), 4)
anova(mVd_int_rob, btt = ":factor\\(n_j\\)")
anova(mVd_int_rob, btt = ":factor\\(tau2_total\\)")

####
#### 4. Numbers quoted in Results 3.1 ####
####
## All shares are group ratios (sums over the cells of a row), so each matches the R2 values beside it.

## 4A. Baseline at rho_e = 0 (table pred-base), by stratum and by factor level
base_stats <- function(x) c(r2_pop = mean(x$r2_pop), mean = mean(x$mean),
                            rec = 100 * sum(x$mean) / sum(x$r2_pop), sd = mean(x$sd))
b0 <- pooled[pooled$rho_e == 0, ]
b0$stratum <- ifelse(b0$n_j == 1, "nj1", "nj>1")   # n_j = 1 is read on its own, never contrasted
print(tab_by(b0, "stratum", base_stats), row.names = FALSE)
for (f in c("n_j", "k", "tau2_total", "sparsity")) print(tab_by(b0, c("stratum", f), base_stats), row.names = FALSE)

## 4A2. Floor cells: n_j > 1, rho_e = 0, under 10% of R2_pop recovered (named in the table note)
b0$rec <- 100 * b0$mean / b0$r2_pop
fl <- b0[b0$n_j > 1 & b0$rec < 10, c(cellvars, "mean", "r2_pop", "rec")]
print(rnd(fl[order(fl$rec), ]), row.names = FALSE)

## 4B. Effect on the mean (table pred-effect): three-part split of R2_pop, loss as % of baseline
split_stats <- function(x) c(cells = nrow(x), r2_pop = mean(x$r2_pop),
                             R2_0 = mean(x$mean0), R2_d = mean(x$mean),
                             delta = mean(x$est), mcse = sqrt(sum(x$se^2)) / nrow(x),
                             delta_per_sd0  = mean(x$est / x$sd0),   # change in units of one replication SD
                             rec_pct        = 100 * sum(x$mean) / sum(x$r2_pop),
                             lost_rho_pct   = 100 * sum(x$mean0 - x$mean) / sum(x$r2_pop),
                             lost_0_pct     = 100 * sum(x$r2_pop - x$mean0) / sum(x$r2_pop),
                             share_base_pct = 100 * sum(x$mean0 - x$mean) / sum(x$mean0))
c8 <- contr[contr$rho_e == 0.8, ]
print(tab_by(contr, "rho_e", split_stats), row.names = FALSE)
for (f in c("n_j", "tau2_total", "k", "sparsity")) print(tab_by(c8, f, split_stats), row.names = FALSE)

## 4C. Stability (table pred-effect, SD ratio): mean replication SD at rho_e = 0 and at the dose;
##     SD ratio as a geometric mean over cells
sd_stats <- function(x) c(SD_0 = mean(x$sd0), SD_d = mean(x$sd), ratio = exp(mean(log(x$sd / x$sd0))))
print(tab_by(contr, "rho_e", sd_stats), row.names = FALSE)
for (f in c("n_j", "tau2_total", "k", "sparsity")) print(tab_by(c8, f, sd_stats), row.names = FALSE)

## 4D. Grid behind fig_prediction, averaged over k and sparsity: rows n_j, columns dose, one block per tau2_total
grid_idx <- list(n_j = contr$n_j, dose = contr$rho_e, tau2 = contr$tau2_total)
round(tapply(contr$est_pct, grid_idx, mean), 2)                    # change in mean R2_OOB, % of R2_pop
round(exp(tapply(log(contr$sd / contr$sd0), grid_idx, mean)), 3)   # SD ratio, geometric mean

## 4E. Error vs scale: R2_OOB = 1 - MSE_OOB / V*, so the change splits into a larger MSE_OOB
##     (V* held at its rho_e = 0 value) and a smaller V* (the rest)
err_stats <- function(x) {
  from_mse <- -(x$mse_oob - x$mse0) / x$v0
  from_v   <- x$mse_oob * (1 / x$v0 - 1 / x$var_y)
  c(d_mse = mean(x$mse_oob - x$mse0), d_v = mean(x$var_y - x$v0),
    from_mse = mean(from_mse), from_v = mean(from_v),
    pct_from_v = 100 * sum(from_v) / sum(from_mse + from_v))
}
print(tab_by(contr, "rho_e", err_stats), row.names = FALSE)
for (f in c("n_j", "k")) print(tab_by(c8, f, err_stats), row.names = FALSE)




####
#### SELECTION ####
####


####
#### S1. Data: replications scored for selection, with per-replication counts and indicators ####
####
## Selection is scored in every replication that reached pre-selection: "ok" and
## "no_moderators_retained" (sensitivity 0, specificity 1, FDR undefined). Only fit errors are excluded.
sel <- cond[cond$status %in% c("ok", "no_moderators_retained"), ]
stopifnot(nrow(sel) == 350711, !anyNA(sel$sensitivity_ES), !anyNA(sel$specificity_Study))

n_true <- c(sparse = 2, moderate = 3, dense = 4)[sel$sparsity]   # true moderators per block (6 per block in all)
for (B in c("ES", "Study")) {
  sens <- sel[[paste0("sensitivity_", B)]]
  spec <- sel[[paste0("specificity_", B)]]
  sel[[paste0("true_kept_", B)]]  <- sens * n_true
  sel[[paste0("noise_kept_", B)]] <- (1 - spec) * (6 - n_true)
  sel[[paste0("all_true_", B)]]   <- as.numeric(sens == 1)
  sel[[paste0("no_noise_", B)]]   <- as.numeric(spec == 1)
  sel[[paste0("fdr_na_", B)]]     <- as.numeric(is.na(sel[[paste0("fdr_", B)]]))
}
sel$exact    <- as.numeric(sel$sensitivity_overall == 1 & sel$specificity_overall == 1)
sel$gap_sens <- sel$sensitivity_ES - sel$sensitivity_Study
sel$gap_spec <- sel$specificity_ES - sel$specificity_Study
sel$gap_fdr  <- sel$fdr_ES - sel$fdr_Study                        # NA when either block kept nothing

####
#### S2. One row per condition: mean of every selection measure over its replications ####
####
sel_mets <- c("sensitivity_ES", "sensitivity_Study", "specificity_ES", "specificity_Study",
              "fdr_ES", "fdr_Study", "fdr_na_ES", "fdr_na_Study",
              "true_kept_ES", "true_kept_Study", "noise_kept_ES", "noise_kept_Study",
              "all_true_ES", "all_true_Study", "no_noise_ES", "no_noise_Study", "exact",
              "sensitivity_overall", "specificity_overall", "fdr_overall",
              "rank_correlation", "inversion_rate_overall", "inversion_rate_ES", "inversion_rate_Study",
              "rank_weakest_true_ES", "rank_weakest_true_Study")
selc <- aggregate(sel[sel_mets], by = list(condition_id = sel$condition_id), FUN = mean, na.rm = TRUE)
selc <- merge(selc, design, by = "condition_id")
selc$n_true <- c(sparse = 2, moderate = 3, dense = 4)[selc$sparsity]
dep <- selc[selc$n_j > 1, ]                                       # dependent block, all doses

####
#### S3. Descriptives at rho_e = 0: how well MetaForest selects without correlation (baseline table) ####
####
## Per block: sensitivity, specificity, FDR and share of analyses with FDR undefined (%); true moderators
## found and noise moderators kept per analysis (counts, of n_true true and 6 - n_true noise); share of
## analyses keeping every true moderator and keeping no noise moderator (%). Rows average the conditions
## at one level of a design factor (dependent block); n_j = 1 is read on its own.
block_stats <- function(B) function(x) c(
  n_true     = mean(x$n_true),
  sens       = 100 * mean(x[[paste0("sensitivity_", B)]]),
  spec       = 100 * mean(x[[paste0("specificity_", B)]]),
  fdr        = 100 * mean(x[[paste0("fdr_", B)]], na.rm = TRUE),
  fdr_undef  = 100 * mean(x[[paste0("fdr_na_", B)]]),
  true_kept  = mean(x[[paste0("true_kept_", B)]]),
  noise_kept = mean(x[[paste0("noise_kept_", B)]]),
  all_true   = 100 * mean(x[[paste0("all_true_", B)]]),
  no_noise   = 100 * mean(x[[paste0("no_noise_", B)]]))

s0 <- selc[selc$rho_e == 0, ]
s0$stratum <- ifelse(s0$n_j == 1, "nj1", "nj>1")
for (B in c("ES", "Study")) {
  cat("\n==== Baseline, block", B, "====\n")
  print(tab_by(s0, "stratum", block_stats(B)), row.names = FALSE)
  for (f in c("n_j", "k", "tau2_total", "sparsity"))
    print(tab_by(s0[s0$n_j > 1, ], f, block_stats(B)), row.names = FALSE)
}
cat("\nWhole list exactly right, % of analyses:\n")
print(round(100 * tapply(s0$exact, s0$stratum, mean), 1))

####
#### S4. Effect of rho_e, descriptive: the same measures at each dose (dependent block, 81 cells per dose) ####
####
## The rho_e = 0 row is the reference. Every dose has the same 81 cells, so a difference from that row
## equals the average matched change. fig_sel_rates, fig_sel_counts and fig_sel_recovery plot these rows.
for (B in c("ES", "Study")) {
  cat("\n==== By dose, block", B, "====\n")
  print(tab_by(dep, "rho_e", block_stats(B)), row.names = FALSE)
}
cat("\nWhole list exactly right by dose, %:\n")
print(round(100 * tapply(dep$exact, dep$rho_e, mean), 1))

####
#### S4b. Split against the benchmark (table sel-split): the selection counterpart of 4B ####
####
## Benchmark: 100% for sensitivity and specificity, 0 for the FDR. Each condition at rho_e > 0 is paired
## with its rho_e = 0 twin over ALL 81 cells (no logit here, so no condition drops out and the by-dose
## rows reproduce the S4 rates). A row averages the cells of a group; the benchmark is 100 in every
## cell, so a share of the benchmark is simply a mean in percentage points.
##   rec        rate at the dose                          (recovered)
##   lost_rho   rate at rho_e = 0 minus rate at the dose  (lost to rho_e; negative = the rate rose)
##   lost_0     100 minus rate at rho_e = 0               (lost already at rho_e = 0; rec at rho_e = 0 = 100 - lost_0)
##   loss_base  lost_rho as % of the rate at rho_e = 0    (group ratio, as share_base_pct in 4B)
## FDR (lower is better): fdr_0 = rate at rho_e = 0 (already present); fdr_add = rise from rho_e = 0 to
## the dose (added by rho_e); fdr_add_base = that rise as % of the rate at rho_e = 0. A pair with an
## undefined condition-mean FDR on either side is skipped in the FDR columns only.
s_pair <- merge(dep[dep$rho_e > 0, ], dep[dep$rho_e == 0, ], by = cellvars, suffixes = c("", "0"))
stopifnot(nrow(s_pair) == 243)
sel_split <- function(B) function(x) {
  out <- NULL
  for (m in c("sensitivity", "specificity")) {
    a  <- 100 * x[[paste0(m, "_", B)]]                  # rate at the dose, %
    a0 <- 100 * x[[paste0(m, "_", B, "0")]]             # rate at rho_e = 0 (baseline), %
    out <- c(out, setNames(c(mean(a), mean(a0 - a), mean(100 - a0), 100 * sum(a0 - a) / sum(a0)),
                           paste0(substr(m, 1, 4), c("_rec", "_lost_rho", "_lost_0", "_loss_base"))))
  }
  f  <- 100 * x[[paste0("fdr_", B)]]; f0 <- 100 * x[[paste0("fdr_", B, "0")]]
  ok <- is.finite(f) & is.finite(f0)
  c(out, fdr_0 = mean(f0[ok]), fdr_add = mean(f[ok] - f0[ok]),
    fdr_add_base = 100 * sum(f[ok] - f0[ok]) / sum(f0[ok]))
}
for (B in c("ES", "Study")) {
  cat("\n==== Split against the benchmark, block", B, ": by dose (81 cells) ====\n")
  print(tab_by(s_pair, "rho_e", sel_split(B)), row.names = FALSE)
  cat("==== Same at rho_e = 0.8, by level of a design factor (27 cells) ====\n")
  for (f in c("n_j", "tau2_total", "k", "sparsity"))
    print(tab_by(s_pair[s_pair$rho_e == 0.8, ], f, sel_split(B)), row.names = FALSE)
}

####
#### S5. Matched contrasts and pooled models, one per measure ####
####
## Same machinery as prediction: each condition at rho_e > 0 against its rho_e = 0 twin, then the
## fixed-effect inverse-variance regression with CR2 by cell (add_f, int_f). Scale (Methods 2.5.4):
## rates and recovery frequencies on the logit (exp(coefficient) = odds ratio), the rank correlation on
## Fisher's z, block gaps and weakest-true ranks raw. est_pp keeps the change in percentage points.
## A condition whose mean is exactly 0 or 1 has no logit and no Monte Carlo variance and drops out;
## 'sat' counts these conditions per measure.
sel_fit <- function(metric, scale = c("logit", "fisher", "raw")) {
  scale <- match.arg(scale)
  z <- sel[[metric]]
  n <- tapply(z, sel$condition_id, function(v) sum(!is.na(v)))
  p <- tapply(z, sel$condition_id, mean, na.rm = TRUE)
  s <- tapply(z, sel$condition_id, sd,   na.rm = TRUE)
  d <- merge(data.frame(condition_id = as.integer(names(n)), n = as.vector(n), p = as.vector(p),
                        mcse = as.vector(s) / sqrt(as.vector(n))), design, by = "condition_id")
  sat <- sum(d$p %in% c(0, 1))
  if (scale == "logit") {
    q <- pmin(pmax(d$p, 0.5 / d$n), 1 - 0.5 / d$n)
    d$y <- log(q / (1 - q)); d$sey <- d$mcse / (q * (1 - q))
  } else if (scale == "fisher") {
    d$y <- atanh(d$p);       d$sey <- d$mcse / (1 - d$p^2)
  } else {
    d$y <- d$p;              d$sey <- d$mcse
  }
  d  <- d[is.finite(d$y) & is.finite(d$sey) & d$sey > 0, ]
  r0 <- d[d$rho_e == 0 & d$n_j > 1, c(cellvars, "y", "sey", "p")]
  names(r0) <- c(cellvars, "y0", "sey0", "p0")
  cc <- merge(d[d$rho_e > 0, c(cellvars, "rho_e", "y", "sey", "p")], r0, by = cellvars)
  cc$est    <- cc$y - cc$y0                    # change on the analysis scale (log OR, z or raw)
  cc$se     <- sqrt(cc$sey^2 + cc$sey0^2)
  cc$est_pp <- 100 * (cc$p - cc$p0)            # change on the original scale, x 100
  cc$cell   <- interaction(cc[cellvars], drop = TRUE)
  add <- rma(est, sei = se, mods = add_f, data = cc, method = "FE")
  int <- rma(est, sei = se, mods = int_f, data = cc, method = "FE")
  list(contr = cc, scale = scale, sat = sat,
       add = robust(add, cluster = cc$cell, clubSandwich = TRUE),
       int = robust(int, cluster = cc$cell, clubSandwich = TRUE))
}

head_mets <- c("sensitivity_ES", "sensitivity_Study", "specificity_ES", "specificity_Study", "fdr_ES", "fdr_Study")
rec_mets  <- c("all_true_ES", "all_true_Study", "no_noise_ES", "no_noise_Study", "exact")
gap_mets  <- c("gap_sens", "gap_spec", "gap_fdr")
app_mets  <- c("sensitivity_overall", "specificity_overall", "fdr_overall",
               "inversion_rate_overall", "inversion_rate_ES", "inversion_rate_Study")
fits <- c(sapply(c(head_mets, rec_mets, app_mets), sel_fit, scale = "logit", simplify = FALSE),
          sapply(c(gap_mets, "rank_weakest_true_ES", "rank_weakest_true_Study"), sel_fit,
                 scale = "raw", simplify = FALSE),
          list(rank_correlation = sel_fit("rank_correlation", scale = "fisher")))
cat("\nConditions with mean exactly 0 or 1 (dropped from that measure's model):\n")
print(sapply(fits, `[[`, "sat"))

####
#### S6. Tests: pooled-model coefficients with 95% CI, and joint tests of the dose interactions ####
####
## Rates and recovery frequencies: odds ratios (OR > 1 = the rho_e effect raises the rate more than in the
## base level). Block gaps: change in the ES minus Study gap, percentage points. Joint tests: F and p for
## the four dose x n_j terms and the four dose x tau2_total terms of the interaction model.
ci_tab <- function(r, tf = identity, digits = 3) {
  b   <- tf(cbind(r$beta[, 1], r$ci.lb, r$ci.ub))
  fmt <- paste0("%.", digits, "f [%.", digits, "f, %.", digits, "f]")
  setNames(sprintf(fmt, b[, 1], b[, 2], b[, 3]), rownames(r$beta))
}
cat("\n==== Odds ratios, additive models: headline rates ====\n")
print(noquote(sapply(head_mets, function(m) ci_tab(fits[[m]]$add, exp))))
cat("\n==== Odds ratios, additive models: recovery frequencies ====\n")
print(noquote(sapply(rec_mets, function(m) ci_tab(fits[[m]]$add, exp))))
cat("\n==== Block gaps (ES minus Study), additive models, percentage points ====\n")
print(noquote(sapply(gap_mets, function(m) ci_tab(fits[[m]]$add, function(x) 100 * x, 2))))

jt <- t(sapply(c(head_mets, rec_mets, gap_mets), function(m) {
  a <- anova(fits[[m]]$int, btt = ":factor\\(n_j\\)")
  b <- anova(fits[[m]]$int, btt = ":factor\\(tau2_total\\)")
  c(F_nj = a$QM, p_nj = a$QMp, F_tau = b$QM, p_tau = b$QMp)
}))
cat("\n==== Joint tests of the dose interactions ====\n")
print(round(jt, 4))

####
#### S7. Where the effect concentrates: change at rho_e = 0.8 by level of a design factor ####
####
## Rates and recovery frequencies: matched change in percentage points. Counts: change in true moderators
## found and noise moderators kept per analysis (balanced cells, so a difference of means).
where_pp <- function(f) sapply(c(head_mets, rec_mets), function(m) {
  cc <- fits[[m]]$contr; cc <- cc[cc$rho_e == 0.8, ]
  round(tapply(cc$est_pp, cc[[f]], mean), 2)
})
where_cnt <- function(f) {
  a8 <- dep[dep$rho_e == 0.8, ]; a0 <- dep[dep$rho_e == 0, ]
  sapply(c("true_kept_ES", "true_kept_Study", "noise_kept_ES", "noise_kept_Study"),
         function(v) round(tapply(a8[[v]], a8[[f]], mean) - tapply(a0[[v]], a0[[f]], mean), 3))
}
for (f in c("n_j", "tau2_total", "k", "sparsity")) {
  cat("\n==== Change at rho_e = 0.8 by", f, ": percentage points ====\n"); print(where_pp(f))
  cat("==== Change at rho_e = 0.8 by", f, ": moderators per analysis ====\n"); print(where_cnt(f))
}

####
#### S8. Appendix: ranking measures, overall-list rates, interaction models ####
####
## Ranking by dose: rank correlation of importance with |beta|, inversion rates (%), weakest-true rank
## (1 = top of 12). A dropped moderator scores importance 0, so these partly restate retention.
rank_stats <- function(x) c(rank_cor   = mean(x$rank_correlation, na.rm = TRUE),
                            inv        = 100 * mean(x$inversion_rate_overall),
                            inv_ES     = 100 * mean(x$inversion_rate_ES),
                            inv_Study  = 100 * mean(x$inversion_rate_Study),
                            weak_ES    = mean(x$rank_weakest_true_ES),
                            weak_Study = mean(x$rank_weakest_true_Study))
cat("\n==== Ranking measures by dose (dependent block) ====\n")
print(tab_by(dep, "rho_e", rank_stats), row.names = FALSE)
cat("\n==== Odds ratios, additive models: overall list and inversion rates ====\n")
print(noquote(sapply(app_mets, function(m) ci_tab(fits[[m]]$add, exp))))
cat("\n==== Raw changes, additive models: rank correlation (Fisher z), weakest-true ranks ====\n")
print(noquote(cbind(rank_correlation = ci_tab(fits$rank_correlation$add),
                    weak_ES          = ci_tab(fits$rank_weakest_true_ES$add, digits = 2),
                    weak_Study       = ci_tab(fits$rank_weakest_true_Study$add, digits = 2))))
cat("\n==== Odds ratios, interaction models: headline rates ====\n")
print(noquote(sapply(head_mets, function(m) ci_tab(fits[[m]]$int, exp))))


####
#### Appendix: weights by rho_e (Table 22) ####
####
w22 <- cond[cond$n_j > 1 & cond$status == "ok", ]
cat("\n==== Weights chosen by cross-validation (%), by rho_e ====\n")
print(round(100 * prop.table(table(w22$selected_weights, w22$rho_e), 2), 1))
cat("\n==== Initial tau2, mean by tau2_total (rows) and rho_e (columns) ====\n")
print(round(tapply(w22$tau2_initial, list(w22$tau2_total, w22$rho_e), mean), 3))
cat("\n==== Initial tau2, SD by tau2_total (rows) and rho_e (columns) ====\n")
print(round(tapply(w22$tau2_initial, list(w22$tau2_total, w22$rho_e), sd), 3))
