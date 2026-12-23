# Numbers, tables and pooled models of the Results.
# Run from the project root. Reads the table written by R/04_Results.R.
library(metafor)   # robust(clubSandwich = TRUE) also needs clubSandwich installed

cond <- read.csv("data/results/results_condition.csv")
design <- unique(cond[c("condition_id", "tau2_total", "k", "n_j", "rho_e", "sparsity", "dep_structure")])

# Datasets without a final forest
print(table(cond$status))
fails <- cond[cond$status == "fit_error", ]
print(table(fails$fit_error))
print(unique(fails[c("condition_id", "k", "n_j")]))

####
#### DESIGN CHECKS ####
####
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

cellvars <- c("k", "n_j", "tau2_total", "sparsity")   # a cell = one combination of these four factors
rnd <- function(d, k = 4) { num <- sapply(d, is.numeric); d[num] <- round(d[num], k); d }
tab_by <- function(d, by, f) {                         # f applied to each group of rows, one row per group
  out <- do.call(rbind, lapply(split(d, d[by], drop = TRUE),
                               function(x) data.frame(x[1, by, drop = FALSE], t(f(x)))))
  rownames(out) <- NULL
  rnd(out)
}

####
#### PREDICTION ####
####

#### 1. One row per condition ####
# se_lsd: MCSE of the log SD, with the fourth-moment correction (Appendix)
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
pooled$bias <- pooled$mean - pooled$r2_pop
write.csv(pooled, "data/results/prediction_by_condition.csv", row.names = FALSE)

#### 2. Contrasts: each condition at rho_e > 0 against its rho_e = 0 twin (81 cells x 3 values) ####
ref <- pooled[pooled$rho_e == 0 & pooled$n_j > 1, c(cellvars, "mean", "mcse", "sd", "se_lsd")]
names(ref) <- c(cellvars, "mean0", "mcse0", "sd0", "se_lsd0")
contr <- merge(pooled[pooled$rho_e > 0, c(cellvars, "rho_e", "r2_pop", "mean", "mcse", "sd", "se_lsd")],
               ref, by = cellvars)
stopifnot(nrow(contr) == 243)
contr$cell    <- interaction(contr[cellvars], drop = TRUE)   # cluster for the CR2 standard errors
contr$est     <- contr$mean - contr$mean0                    # change in mean R2_OOB
contr$se      <- sqrt(contr$mcse^2 + contr$mcse0^2)
contr$est_pct <- 100 * contr$est / contr$r2_pop              # same change, % of R2_pop

# Stability: log ratio of the replication SDs
contrV <- contr[c(cellvars, "rho_e", "cell")]
contrV$est <- log(contr$sd) - log(contr$sd0)
contrV$se  <- sqrt(contr$se_lsd^2 + contr$se_lsd0^2)

#### 3. Pooled models: inverse-variance regression of the contrasts, CR2 by cell ####
# Base cell: rho_e = 0.2, n_j = 3, tau2_total = 0.01, k = 20, dense
add_f <- ~ factor(rho_e) + factor(n_j) + factor(tau2_total) + factor(k) + factor(sparsity)
int_f <- ~ factor(rho_e) * factor(n_j) + factor(rho_e) * factor(tau2_total) + factor(k) + factor(sparsity)
pool <- function(d, f)
  robust(rma(est, sei = se, mods = f, data = d, method = "FE"), cluster = d$cell, clubSandwich = TRUE)
exp_ci <- function(r) round(exp(cbind(ratio = r$beta[, 1], lo = r$ci.lb, hi = r$ci.ub)), 4)

# Mean R2_OOB: main and extended model, joint tests of the interactions with rho_e
m_rob     <- pool(contr, add_f)
m_int_rob <- pool(contr, int_f)
print(m_rob)
print(m_int_rob)
print(anova(m_int_rob, btt = ":factor\\(n_j\\)"))
print(anova(m_int_rob, btt = ":factor\\(tau2_total\\)"))

# SD ratio: the same; exp(coefficient) multiplies the ratio
mVd_rob     <- pool(contrV, add_f)
mVd_int_rob <- pool(contrV, int_f)
print(mVd_rob)
print(mVd_int_rob)
print(exp_ci(mVd_rob))
print(exp_ci(mVd_int_rob))
print(anova(mVd_int_rob, btt = ":factor\\(n_j\\)"))
print(anova(mVd_int_rob, btt = ":factor\\(tau2_total\\)"))

#### 4. Tables ####
# Shares are ratios of group sums
factors <- c("n_j", "tau2_total", "k", "sparsity")

# Baseline at rho_e = 0; n_j = 1 is read on its own
base_stats <- function(x) c(r2_pop = mean(x$r2_pop), mean = mean(x$mean),
                            rec = 100 * sum(x$mean) / sum(x$r2_pop), sd = mean(x$sd))
b0 <- pooled[pooled$rho_e == 0, ]
b0$stratum <- ifelse(b0$n_j == 1, "nj1", "nj>1")
print(tab_by(b0, "stratum", base_stats), row.names = FALSE)
for (f in factors) print(tab_by(b0[b0$n_j > 1, ], f, base_stats), row.names = FALSE)

# Conditions that recover less than 10% of R2_pop at rho_e = 0
b0$rec <- 100 * b0$mean / b0$r2_pop
print(rnd(b0[b0$n_j > 1 & b0$rec < 10, c(cellvars, "mean", "r2_pop", "rec")]), row.names = FALSE)

# Effect of rho_e: by value, then at 0.8 by level of each factor
split_stats <- function(x) c(r2_pop = mean(x$r2_pop), R2_0 = mean(x$mean0), R2_d = mean(x$mean),
                             delta          = mean(x$est),
                             rec_pct        = 100 * sum(x$mean) / sum(x$r2_pop),
                             lost_rho_pct   = 100 * sum(x$mean0 - x$mean) / sum(x$r2_pop),
                             lost_0_pct     = 100 * sum(x$r2_pop - x$mean0) / sum(x$r2_pop),
                             share_base_pct = 100 * sum(x$mean0 - x$mean) / sum(x$mean0),
                             SD_0 = mean(x$sd0), SD_d = mean(x$sd),
                             SD_ratio = exp(mean(log(x$sd / x$sd0))))
c8 <- contr[contr$rho_e == 0.8, ]
print(tab_by(contr, "rho_e", split_stats), row.names = FALSE)
for (f in factors) print(tab_by(c8, f, split_stats), row.names = FALSE)

# Values plotted in fig_prediction: change in % of R2_pop, and SD ratio
grid_idx <- list(n_j = contr$n_j, rho_e = contr$rho_e, tau2 = contr$tau2_total)
pred_change <- tapply(contr$est_pct, grid_idx, mean)
pred_ratio  <- exp(tapply(contrV$est, grid_idx, mean))
print(round(pred_change, 2))
print(round(pred_ratio, 3))

####
#### SELECTION ####
####

#### 1. Measures per replication ####
# Every replication that reached pre-selection counts, also those that kept no moderator
sel <- cond[cond$status %in% c("ok", "no_moderators_retained"), ]
for (B in c("ES", "Study")) {
  sel[[paste0("all_true_", B)]] <- as.numeric(sel[[paste0("sensitivity_", B)]] == 1)
  sel[[paste0("no_noise_", B)]] <- as.numeric(sel[[paste0("specificity_", B)]] == 1)
  sel[[paste0("fdr_na_", B)]]   <- as.numeric(is.na(sel[[paste0("fdr_", B)]]))
}
sel$exact    <- as.numeric(sel$sensitivity_overall == 1 & sel$specificity_overall == 1)
sel$gap_sens <- sel$sensitivity_ES - sel$sensitivity_Study
sel$gap_spec <- sel$specificity_ES - sel$specificity_Study
sel$gap_fdr  <- sel$fdr_ES - sel$fdr_Study

#### 2. One row per condition ####
sel_mets <- c("sensitivity_ES", "sensitivity_Study", "specificity_ES", "specificity_Study",
              "fdr_ES", "fdr_Study", "fdr_na_ES", "fdr_na_Study",
              "all_true_ES", "all_true_Study", "no_noise_ES", "no_noise_Study", "exact",
              "rank_correlation", "inversion_rate_overall", "inversion_rate_ES", "inversion_rate_Study",
              "rank_weakest_true_ES", "rank_weakest_true_Study")
selc <- aggregate(sel[sel_mets], by = list(condition_id = sel$condition_id), FUN = mean, na.rm = TRUE)
selc <- merge(selc, design, by = "condition_id")
dep  <- selc[selc$n_j > 1, ]

#### 3. Rates in %: at rho_e = 0 by level of each factor, then by value of rho_e ####
block_stats <- function(B) function(x) c(
  sens      = 100 * mean(x[[paste0("sensitivity_", B)]]),
  spec      = 100 * mean(x[[paste0("specificity_", B)]]),
  fdr       = 100 * mean(x[[paste0("fdr_", B)]], na.rm = TRUE),
  fdr_undef = 100 * mean(x[[paste0("fdr_na_", B)]]),
  all_true  = 100 * mean(x[[paste0("all_true_", B)]]),
  no_noise  = 100 * mean(x[[paste0("no_noise_", B)]]))
s0 <- selc[selc$rho_e == 0, ]
s0$stratum <- ifelse(s0$n_j == 1, "nj1", "nj>1")
for (B in c("ES", "Study")) {
  print(tab_by(s0, "stratum", block_stats(B)), row.names = FALSE)
  for (f in factors) print(tab_by(s0[s0$n_j > 1, ], f, block_stats(B)), row.names = FALSE)
  print(tab_by(dep, "rho_e", block_stats(B)), row.names = FALSE)
}
print(round(100 * tapply(s0$exact, s0$stratum, mean), 1))   # whole list right
print(round(100 * tapply(dep$exact, dep$rho_e, mean), 1))

#### 4. Split against the benchmark ####
# rec: rate at rho_e > 0; lost_rho: lost from rho_e = 0; lost_0: lost already at rho_e = 0;
# loss_base: lost_rho as % of the rate at rho_e = 0. FDR: rate at rho_e = 0 and what rho_e adds.
s_pair <- merge(dep[dep$rho_e > 0, ], dep[dep$rho_e == 0, ], by = cellvars, suffixes = c("", "0"))
sel_split <- function(B) function(x) {
  out <- NULL
  for (m in c("sensitivity", "specificity")) {
    a  <- 100 * x[[paste0(m, "_", B)]]
    a0 <- 100 * x[[paste0(m, "_", B, "0")]]
    out <- c(out, setNames(c(mean(a), mean(a0 - a), mean(100 - a0), 100 * sum(a0 - a) / sum(a0)),
                           paste0(substr(m, 1, 4), c("_rec", "_lost_rho", "_lost_0", "_loss_base"))))
  }
  f <- 100 * x[[paste0("fdr_", B)]]; f0 <- 100 * x[[paste0("fdr_", B, "0")]]
  c(out, fdr_0 = mean(f0), fdr_add = mean(f - f0), fdr_add_base = 100 * sum(f - f0) / sum(f0))
}
for (B in c("ES", "Study")) {
  print(tab_by(s_pair, "rho_e", sel_split(B)), row.names = FALSE)
  for (f in factors) print(tab_by(s_pair[s_pair$rho_e == 0.8, ], f, sel_split(B)), row.names = FALSE)
}

#### 5. Pooled models, one per measure ####
# Same contrasts and models as for prediction. Rates on the logit, the rank correlation on
# Fisher's z, block gaps raw. Conditions with a mean of exactly 0 or 1 drop out (counted in sat).
sel_fit <- function(metric, scale) {
  z <- sel[[metric]]
  n <- tapply(z, sel$condition_id, function(v) sum(!is.na(v)))
  p <- tapply(z, sel$condition_id, mean, na.rm = TRUE)
  s <- tapply(z, sel$condition_id, sd,   na.rm = TRUE)
  d <- merge(data.frame(condition_id = as.integer(names(n)), p = as.vector(p),
                        mcse = as.vector(s) / sqrt(as.vector(n))), design, by = "condition_id")
  sat <- sum(d$p %in% c(0, 1))
  if (scale == "logit") {
    d$y <- qlogis(d$p); d$sey <- d$mcse / (d$p * (1 - d$p))
  } else if (scale == "fisher") {
    d$y <- atanh(d$p);  d$sey <- d$mcse / (1 - d$p^2)
  } else {
    d$y <- d$p;         d$sey <- d$mcse
  }
  d  <- d[is.finite(d$y) & is.finite(d$sey) & d$sey > 0, ]
  r0 <- d[d$rho_e == 0 & d$n_j > 1, c(cellvars, "y", "sey")]
  names(r0) <- c(cellvars, "y0", "sey0")
  cc <- merge(d[d$rho_e > 0, c(cellvars, "rho_e", "y", "sey")], r0, by = cellvars)
  cc$est  <- cc$y - cc$y0
  cc$se   <- sqrt(cc$sey^2 + cc$sey0^2)
  cc$cell <- interaction(cc[cellvars], drop = TRUE)
  list(sat = sat, add = pool(cc, add_f), int = pool(cc, int_f))
}
head_mets <- c("sensitivity_ES", "sensitivity_Study", "specificity_ES", "specificity_Study", "fdr_ES", "fdr_Study")
rec_mets  <- c("all_true_ES", "all_true_Study", "no_noise_ES", "no_noise_Study", "exact")
gap_mets  <- c("gap_sens", "gap_spec", "gap_fdr")
fits <- c(sapply(c(head_mets, rec_mets), sel_fit, scale = "logit", simplify = FALSE),
          sapply(gap_mets, sel_fit, scale = "raw", simplify = FALSE),
          list(rank_correlation = sel_fit("rank_correlation", scale = "fisher")))
print(sapply(fits, `[[`, "sat"))

ci_tab <- function(r, tf = identity, digits = 3) {
  b   <- tf(cbind(r$beta[, 1], r$ci.lb, r$ci.ub))
  fmt <- paste0("%.", digits, "f [%.", digits, "f, %.", digits, "f]")
  setNames(sprintf(fmt, b[, 1], b[, 2], b[, 3]), rownames(r$beta))
}
# Odds ratios of the six rates
print(noquote(sapply(head_mets, function(m) ci_tab(fits[[m]]$add, exp))))
# Block gaps, percentage points
print(noquote(sapply(gap_mets, function(m) ci_tab(fits[[m]]$add, function(x) 100 * x, 2))))
# Rank correlation, Fisher's z
print(noquote(ci_tab(fits$rank_correlation$add)))

# Joint tests of the interactions with rho_e, extended models
joint <- t(sapply(c(head_mets, rec_mets, gap_mets), function(m) {
  a <- anova(fits[[m]]$int, btt = ":factor\\(n_j\\)")
  b <- anova(fits[[m]]$int, btt = ":factor\\(tau2_total\\)")
  c(F_nj = a$QM, p_nj = a$QMp, F_tau = b$QM, p_tau = b$QMp)
}))
print(round(joint, 4))

#### 6. Importance rankings by value of rho_e ####
rank_stats <- function(x) c(rank_cor   = mean(x$rank_correlation),
                            inv        = 100 * mean(x$inversion_rate_overall),
                            inv_ES     = 100 * mean(x$inversion_rate_ES),
                            inv_Study  = 100 * mean(x$inversion_rate_Study),
                            weak_ES    = mean(x$rank_weakest_true_ES),
                            weak_Study = mean(x$rank_weakest_true_Study))
print(tab_by(dep, "rho_e", rank_stats))

####
#### WEIGHTS ####
####
# Weights chosen by cross-validation (%), and mean and SD of the initial tau2
w <- ok[ok$n_j > 1, ]
print(round(100 * prop.table(table(w$selected_weights, w$rho_e), 2), 1))
print(round(tapply(w$tau2_initial, list(w$tau2_total, w$rho_e), mean), 3))
print(round(tapply(w$tau2_initial, list(w$tau2_total, w$rho_e), sd), 3))
