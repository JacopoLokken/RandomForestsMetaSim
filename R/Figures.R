#### Figure 2: prediction under sampling-error correlation (Results 3.1) ####
#### Needs contr and contrV from R/05_Analysis.R, same session.
#### Writes R/Figures/fig_prediction.pdf: vector, no title; the caption lives in the manuscript.

fig_dir <- "R/Figures"   # run from the project root
dir.create(fig_dir, showWarnings = FALSE)
pal <- c(blue = "#2a78d6", orange = "#eb6834")
## Values plotted: means over k and sparsity per n_j x dose x tau2_total; dose 0 is the reference
dose <- c(0, 0.2, 0.5, 0.8)
nj   <- c(3, 5, 10)
tau  <- c(0.01, 0.04, 0.16)
A <- tapply(contr$est_pct, list(contr$n_j, contr$rho_e, contr$tau2_total), base::mean)        # change, % of R2_pop
B <- exp(tapply(contrV$est, list(contrV$n_j, contrV$rho_e, contrV$tau2_total), base::mean))  # SD ratio, geometric mean
round(A, 2)   # reprint: same numbers as block C of the analysis
round(B, 3)

## One style per n_j: colour, line type and symbol, so it also reads in greyscale
cols <- c("#2a78d6", "#eb6834", "#1baf7a")   # n_j = 3 blue, 5 orange, 10 green
ltys <- c(3, 2, 1)                           # dotted, dashed, solid
pchs <- c(16, 17, 15)                        # circle, triangle, square
nj_lab <- sapply(nj, function(v) as.expression(bquote(n[j] == .(v))))

pdf(file.path(fig_dir, "fig_prediction.pdf"), width = 7.5, height = 5.8, pointsize = 10)
par(mfrow = c(2, 3), mar = c(2.6, 3.2, 1.8, 1.0), oma = c(2.0, 2.8, 3.2, 0.8),
    mgp = c(2, 0.55, 0), tcl = -0.3, las = 1)

for (row in 1:2) {
  for (t in seq_along(tau)) {
    tt <- as.character(tau[t])
    if (row == 1) {
      M <- cbind(0, A[as.character(nj), c("0.2", "0.5", "0.8"), tt])
      ylim <- c(-22, 0); logy <- ""; ref <- 0; yt <- seq(-20, 0, 5)
    } else {
      M <- cbind(1, B[as.character(nj), c("0.2", "0.5", "0.8"), tt])
      ylim <- c(1, 2.4); logy <- "y"; ref <- 1; yt <- c(1, 1.25, 1.5, 2)
    }
    plot(NA, xlim = c(-0.03, 0.83), ylim = ylim, log = logy, axes = FALSE, xlab = "", ylab = "")
    abline(h = ref, col = "grey80")
    for (i in seq_along(nj))
      lines(dose, M[i, ], type = "b", col = cols[i], lty = ltys[i], pch = pchs[i],
            lwd = 1.8, cex = 1.1)
    axis(1, at = dose, labels = c("0", "0.2", "0.5", "0.8"))
    axis(2, at = yt, labels = if (t == 1) yt else FALSE)
    box(bty = "l")
    if (row == 1) mtext(bquote(tau[total]^2 == .(tau[t])), side = 3, line = 0.4)
  }
}
mtext(expression("Change in mean " * R[OOB]^2 * ", % of " * R[pop]^2),
      side = 2, outer = TRUE, at = 0.75, line = 0.8, las = 0)
mtext("SD ratio", side = 2, outer = TRUE, at = 0.25, line = 0.8, las = 0)
mtext(expression(rho[e]), side = 1, outer = TRUE, line = 0.7)

## Legend across the top, outside the panels
par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
plot.new()
legend("top", legend = nj_lab, col = cols, lty = ltys, pch = pchs, lwd = 1.8, cex = 1.3, pt.cex = 1.3,
       horiz = TRUE, bty = "n", seg.len = 3, x.intersp = 0.6, inset = 0.005)
dev.off()

#### 1. R2_OOB of the 1000 syntheses of one condition, rho_e = 0 vs 0.8 ####
## Middle level of every factor: k = 40, n_j = 5, tau2_total = 0.04, moderate
cell <- design$k == 40 & design$n_j == 5 & design$tau2_total == 0.04 & design$sparsity == "moderate"
id0 <- design$condition_id[cell & design$rho_e == 0]
id8 <- design$condition_id[cell & design$rho_e == 0.8]
x0  <- ok$r2_oob[ok$condition_id == id0]
x8  <- ok$r2_oob[ok$condition_id == id8]
r2p <- ok$r2_max_analytic[ok$condition_id == id0][1]
round(rbind(rho0 = c(id = id0, n = length(x0), mean = mean(x0), sd = sd(x0), pct_le0 = 100 * mean(x0 <= 0)),
            rho8 = c(id = id8, n = length(x8), mean = mean(x8), sd = sd(x8), pct_le0 = 100 * mean(x8 <= 0)),
            r2_pop = c(NA, NA, r2p, NA, NA)), 3)

d0 <- density(x0); d8 <- density(x8)
pdf(file.path(fig_dir, "fig_pred_dist.pdf"), width = 6.5, height = 3.6, pointsize = 10)
par(mar = c(3.4, 3.4, 1, 1), mgp = c(2.1, 0.55, 0), tcl = -0.3, las = 1)
xl <- range(c(d0$x, d8$x, r2p)); yl <- c(0, max(d0$y, d8$y) * 1.05)
plot(NA, xlim = xl, ylim = yl, bty = "l", ylab = "Density",
     xlab = expression(R[OOB]^2 ~ "of a single dataset"))
abline(v = 0, col = "grey80")
polygon(d0$x, d0$y, col = adjustcolor(pal["blue"], 0.25),   border = pal["blue"],   lwd = 1.8)
polygon(d8$x, d8$y, col = adjustcolor(pal["orange"], 0.25), border = pal["orange"], lwd = 1.8, lty = 2)
abline(v = mean(x0), col = pal["blue"],   lwd = 1.5)
abline(v = mean(x8), col = pal["orange"], lwd = 1.5, lty = 2)
abline(v = r2p, lty = 3, lwd = 1.5)
text(r2p, yl[2] * 0.6, expression(R[pop]^2), pos = 4, cex = 0.9)
legend("topleft", legend = c(expression(rho[e] == 0), expression(rho[e] == 0.8)),
       col = pal[c("blue", "orange")], lty = c(1, 2), lwd = 1.8, bty = "n")
dev.off()

#### 2. Three-part split of R2_pop as bars (same group ratios as the effect table) ####
grp <- function(x) 100 * c(rec  = sum(x$mean) / sum(x$r2_pop),
                           lost = sum(x$mean0 - x$mean) / sum(x$r2_pop),
                           miss = sum(x$r2_pop - x$mean0) / sum(x$r2_pop))
c2 <- contr[contr$rho_e == 0.2, ]
rows <- list(rho0 = 100 * c(rec = sum(c2$mean0) / sum(c2$r2_pop), lost = 0,
                            miss = sum(c2$r2_pop - c2$mean0) / sum(c2$r2_pop)))
for (d in c(0.2, 0.5, 0.8)) rows[[paste0("rho", d)]] <- grp(contr[contr$rho_e == d, ])
c8 <- contr[contr$rho_e == 0.8, ]
for (f in c("n_j", "tau2_total", "k", "sparsity"))
  for (lv in sort(unique(c8[[f]]))) rows[[paste(f, lv)]] <- grp(c8[c8[[f]] == lv, ])
S <- do.call(cbind, rows)
round(S, 1)   # same numbers as the effect table

labs <- c(expression(rho[e] == 0 ~ "(reference)"), expression(rho[e] == 0.2), expression(rho[e] == 0.5),
          expression(rho[e] == 0.8), expression(n[j] == 3), expression(n[j] == 5), expression(n[j] == 10),
          expression(tau[total]^2 == 0.01), expression(tau[total]^2 == 0.04), expression(tau[total]^2 == 0.16),
          expression(k == 20), expression(k == 40), expression(k == 100), "Dense", "Moderate", "Sparse")
ord <- rev(seq_len(ncol(S)))                                     # barplot draws bottom-up
sp  <- c(0.3, 0.3, 0.3, 0.8, 0.3, 0.3, 0.8, 0.3, 0.3, 0.8, 0.3, 0.3, 1.5, 0.3, 0.3, 0.3)
cols3 <- c(pal["blue"], pal["orange"], "grey85")

pdf(file.path(fig_dir, "fig_pred_split.pdf"), width = 6.5, height = 5, pointsize = 10)
par(mar = c(3.4, 8, 2.4, 1), mgp = c(2.1, 0.55, 0), tcl = -0.3, las = 1)
bp <- barplot(S[, ord], horiz = TRUE, col = cols3, border = "white", space = sp,
              xlim = c(0, 100), axes = FALSE, names.arg = rep("", ncol(S)))
abline(h = mean(bp[12:13]), col = "grey70", lty = 2)            # dose rows above, rho_e = 0.8 by factor below
axis(1, at = seq(0, 100, 20))
axis(2, at = bp, labels = labs[ord], tick = FALSE, line = -0.6)
mtext(expression("% of " * R[pop]^2), side = 1, line = 2.1)
legend("top", inset = c(0, -0.09), xpd = NA, horiz = TRUE, bty = "n", fill = cols3, border = "white",
       legend = c("Recovered", expression("Lost from " * rho[e] == 0), expression("Lost already at " * rho[e] == 0)))
dev.off()

#### 3. Forest plot of the pooled models (same coefficients as the model table) ####
terms <- c("intrcpt", "factor(rho_e)0.5", "factor(rho_e)0.8", "factor(n_j)5", "factor(n_j)10",
           "factor(tau2_total)0.04", "factor(tau2_total)0.16", "factor(k)40", "factor(k)100",
           "factor(sparsity)moderate", "factor(sparsity)sparse")
coefs <- function(r, expo = FALSE) {
  out <- cbind(est = r$beta[, 1], lo = r$ci.lb, hi = r$ci.ub)
  rownames(out) <- rownames(r$beta)
  out <- out[terms, ]
  if (expo) exp(out) else out
}
Fm <- coefs(m_rob)                  # change in mean R2_OOB, R2 points (the % of R2_pop model is not reported)
Fs <- coefs(mVd_rob, expo = TRUE)   # SD ratio multiplier
round(cbind(Fm, Fs), 3)

flabs <- c(expression(rho[e] == 0.2 ~ "(base cell)"), expression(rho[e] == 0.5 ~ "(beyond 0.2)"),
           expression(rho[e] == 0.8 ~ "(beyond 0.2)"), expression(n[j] == 5 ~ "vs 3"),
           expression(n[j] == 10 ~ "vs 3"), expression(tau[total]^2 == 0.04 ~ "vs 0.01"),
           expression(tau[total]^2 == 0.16 ~ "vs 0.01"), expression(k == 40 ~ "vs 20"),
           expression(k == 100 ~ "vs 20"), "Moderate vs dense", "Sparse vs dense")
steps <- c(0, 1.6, 1, 1.6, 1, 1.6, 1, 1.6, 1, 1.6, 1)           # gaps between factor groups
y     <- max(cumsum(steps)) - cumsum(steps)
fcol  <- ifelse(grepl("n_j|tau2", terms), pal["blue"], "black") # focal factors in blue

pdf(file.path(fig_dir, "fig_pred_forest.pdf"), width = 7, height = 4.2, pointsize = 10)
layout(matrix(1:2, 1), widths = c(1.75, 1))
par(mgp = c(2.1, 0.55, 0), tcl = -0.3, las = 1)
par(mar = c(3.4, 10.5, 1, 0.8))
plot(NA, xlim = c(-0.042, 0.018), ylim = range(y) + c(-0.6, 0.6), axes = FALSE, xlab = "", ylab = "")
abline(v = 0, col = "grey75")
segments(Fm[, "lo"], y, Fm[, "hi"], y, col = fcol, lwd = 1.8)
points(Fm[, "est"], y, pch = 16, col = fcol, cex = 1.1)
axis(1, at = c(-0.04, -0.03, -0.02, -0.01, 0, 0.01)); axis(2, at = y, labels = flabs, tick = FALSE)
mtext(expression("Change in mean " * R[OOB]^2 * ", " * R^2 * " points"), side = 1, line = 2.2)
par(mar = c(3.4, 0.8, 1, 1))
plot(NA, xlim = c(0.75, 1.45), ylim = range(y) + c(-0.6, 0.6), log = "x", axes = FALSE, xlab = "", ylab = "")
abline(v = 1, col = "grey75")
segments(Fs[, "lo"], y, Fs[, "hi"], y, col = fcol, lwd = 1.8)
points(Fs[, "est"], y, pch = 16, col = fcol, cex = 1.1)
axis(1, at = c(0.8, 1, 1.2, 1.4))
mtext("SD ratio (multiplier)", side = 1, line = 2.2)
dev.off()

#### Selection figures (Results 3.2) ####
#### Needs selc and fits from the selection section of R/05_Analysis.R, same session.
#### Same styles as fig_prediction: one colour, line type and symbol per n_j.
fig_dir <- "R/Figures"   # run from the project root
dir.create(fig_dir, showWarnings = FALSE)
pal    <- c(blue = "#2a78d6", orange = "#eb6834", green = "#1baf7a")
cols   <- unname(pal); ltys <- c(3, 2, 1); pchs <- c(16, 17, 15)   # n_j = 3, 5, 10
nj     <- c(3, 5, 10); dose <- c(0, 0.2, 0.5, 0.8)
nj_lab <- sapply(nj, function(v) as.expression(bquote(n[j] == .(v))))
blocks <- c(ES = "Effect-size moderators", Study = "Study moderators")
dep    <- selc[selc$n_j > 1, ]

## One panel: a measure (in %) against dose, one line per n_j, averaged over k, tau2_total and sparsity
dose_panel <- function(v, ylim) {
  M  <- 100 * tapply(dep[[v]], list(dep$n_j, dep$rho_e), mean, na.rm = TRUE)
  yt <- pretty(ylim, 4); yt <- yt[yt >= ylim[1] & yt <= ylim[2]]
  plot(NA, xlim = c(-0.03, 0.83), ylim = ylim, axes = FALSE, xlab = "", ylab = "")
  for (i in seq_along(nj))
    lines(dose, M[as.character(nj[i]), as.character(dose)], type = "b",
          col = cols[i], lty = ltys[i], pch = pchs[i], lwd = 1.8, cex = 1.1)
  axis(1, at = dose, labels = c("0", "0.2", "0.5", "0.8")); axis(2, at = yt); box(bty = "l")
  round(M, 1)
}
## Shared y range for one measure across both blocks, so the two rows compare directly
y_range <- function(stem) {
  v <- unlist(lapply(names(blocks), function(B)
    100 * tapply(dep[[paste0(stem, B)]], list(dep$n_j, dep$rho_e), mean, na.rm = TRUE)))
  range(v) + c(-1, 1) * 0.08 * diff(range(v))
}
## n_j legend across the top of the page
top_legend <- function() {
  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  plot.new()
  legend("top", legend = nj_lab, col = cols, lty = ltys, pch = pchs, lwd = 1.8, cex = 1.3, pt.cex = 1.3,
         horiz = TRUE, bty = "n", seg.len = 3, x.intersp = 0.6, inset = 0.005)
}

#### 1. fig_sel_rates: sensitivity, specificity and FDR of each block against dose ####
stems <- c("sensitivity_", "specificity_", "fdr_")
heads <- c("Sensitivity (%)", "Specificity (%)", "False discovery rate (%)")
yr    <- lapply(stems, y_range)
yr[[3]] <- c(10, 35)   # FDR on a wider axis, so a 1-point change does not look large
pdf(file.path(fig_dir, "fig_sel_rates.pdf"), width = 7.5, height = 5.8, pointsize = 10)
par(mfrow = c(2, 3), mar = c(2.6, 3.2, 1.8, 1.0), oma = c(2.0, 3.0, 3.2, 0.8),
    mgp = c(2, 0.55, 0), tcl = -0.3, las = 1)
for (B in names(blocks)) for (j in seq_along(stems)) {
  print(dose_panel(paste0(stems[j], B), yr[[j]]))
  if (B == "ES") mtext(heads[j], side = 3, line = 0.4)
  if (j == 1) mtext(blocks[B], side = 2, line = 2.4, las = 0, font = 2)
}
mtext(expression(rho[e]), side = 1, outer = TRUE, line = 0.7)
top_legend()
dev.off()

#### 2. fig_sel_counts: true moderators found and noise moderators kept per analysis, by dose ####
## Per block an analysis faces on average 3 true and 3 noise moderators (2/4, 3/3, 4/2 by sparsity).
ordB  <- c("Study", "ES")                                        # barplot draws bottom-up
found <- unlist(lapply(ordB, function(B) tapply(dep[[paste0("true_kept_", B)]],  dep$rho_e, mean)))
kept  <- unlist(lapply(ordB, function(B) tapply(dep[[paste0("noise_kept_", B)]], dep$rho_e, mean)))
ntru  <- unlist(lapply(ordB, function(B) tapply(dep$n_true, dep$rho_e, mean)))
round(cbind(found, of_true = ntru, kept, of_noise = 6 - ntru), 2)
labs  <- sapply(rep(c("0", "0.2", "0.5", "0.8"), 2), function(v) as.expression(bquote(rho[e] == .(v))))
sp <- c(0.3, 0.3, 0.3, 0.3, 2.0, 0.3, 0.3, 0.3)
yl <- c(0, 13.2)                                                 # room for the two group headings
pdf(file.path(fig_dir, "fig_sel_counts.pdf"), width = 7.5, height = 4.4, pointsize = 10)
par(mfrow = c(1, 2), oma = c(0, 4.5, 0, 0), mgp = c(2, 0.55, 0), tcl = -0.3, las = 1)
par(mar = c(3.4, 0.5, 2.6, 1))
bp <- barplot(rbind(found, ntru - found), horiz = TRUE, col = c(pal["blue"], "grey85"), border = "white",
              space = sp, xlim = c(0, 3.2), ylim = yl, axes = FALSE, names.arg = rep("", 8))
text(found / 2, bp, sprintf("%.2f", found), col = "white", cex = 0.85)
text(0, bp[4] + 0.8, "Study moderators",       adj = c(0, 0), font = 2, xpd = NA)
text(0, bp[8] + 0.8, "Effect-size moderators", adj = c(0, 0), font = 2, xpd = NA)
axis(1, at = 0:3); axis(2, at = bp, labels = labs, tick = FALSE, line = -0.4)
mtext("True moderators per analysis", side = 1, line = 2.1)
legend("top", inset = c(0, -0.11), xpd = NA, horiz = TRUE, bty = "n", fill = c(pal["blue"], "grey85"),
       border = "white", legend = c("Found", "Missed"))
par(mar = c(3.4, 1, 2.6, 0.5))
bp <- barplot(rbind(kept, (6 - ntru) - kept), horiz = TRUE, col = c(pal["orange"], "grey85"),
              border = "white", space = sp, xlim = c(0, 3.2), ylim = yl, axes = FALSE, names.arg = rep("", 8))
text(kept / 2, bp, sprintf("%.2f", kept), col = "white", cex = 0.85)
axis(1, at = 0:3)
mtext("Noise moderators per analysis", side = 1, line = 2.1)
legend("top", inset = c(0, -0.11), xpd = NA, horiz = TRUE, bty = "n", fill = c(pal["orange"], "grey85"),
       border = "white", legend = c("Kept", "Dropped"))
dev.off()

#### 3. fig_sel_recovery: share of analyses that keep every true / no noise moderator, by block ####
stems <- c("all_true_", "no_noise_")
heads <- c("Every true moderator kept (%)", "No noise moderator kept (%)")
yr    <- lapply(stems, y_range)
pdf(file.path(fig_dir, "fig_sel_recovery.pdf"), width = 6.5, height = 5.8, pointsize = 10)
par(mfrow = c(2, 2), mar = c(2.6, 3.2, 1.8, 1.0), oma = c(2.0, 3.0, 3.2, 0.8),
    mgp = c(2, 0.55, 0), tcl = -0.3, las = 1)
for (B in names(blocks)) for (j in seq_along(stems)) {
  print(dose_panel(paste0(stems[j], B), yr[[j]]))
  if (B == "ES") mtext(heads[j], side = 3, line = 0.4)
  if (j == 1) mtext(blocks[B], side = 2, line = 2.4, las = 0, font = 2)
}
mtext(expression(rho[e]), side = 1, outer = TRUE, line = 0.7)
top_legend()
dev.off()

#### 4. fig_sel_forest: odds ratios of the pooled models for the six headline rates ####
terms <- c("intrcpt", "factor(rho_e)0.5", "factor(rho_e)0.8", "factor(n_j)5", "factor(n_j)10",
           "factor(tau2_total)0.04", "factor(tau2_total)0.16", "factor(k)40", "factor(k)100",
           "factor(sparsity)moderate", "factor(sparsity)sparse")
flabs <- c(expression(rho[e] == 0.2 ~ "(base cell)"), expression(rho[e] == 0.5 ~ "(beyond 0.2)"),
           expression(rho[e] == 0.8 ~ "(beyond 0.2)"), expression(n[j] == 5 ~ "vs 3"),
           expression(n[j] == 10 ~ "vs 3"), expression(tau[total]^2 == 0.04 ~ "vs 0.01"),
           expression(tau[total]^2 == 0.16 ~ "vs 0.01"), expression(k == 40 ~ "vs 20"),
           expression(k == 100 ~ "vs 20"), "Moderate vs dense", "Sparse vs dense")
steps <- c(0, 1.6, 1, 1.6, 1, 1.6, 1, 1.6, 1, 1.6, 1)
y     <- max(cumsum(steps)) - cumsum(steps)
fcol  <- ifelse(grepl("n_j|tau2", terms), pal["blue"], "black")   # focal factors in blue
OR <- function(m) {
  r <- fits[[m]]$add
  b <- exp(cbind(est = r$beta[, 1], lo = r$ci.lb, hi = r$ci.ub)); rownames(b) <- rownames(r$beta)
  b[terms, ]
}
mets6 <- c("sensitivity_ES", "specificity_ES", "fdr_ES", "sensitivity_Study", "specificity_Study", "fdr_Study")
tits  <- c("Sensitivity, ES", "Specificity, ES", "FDR, ES", "Sensitivity, Study", "Specificity, Study", "FDR, Study")
xl    <- range(unlist(lapply(mets6, function(m) OR(m)[, c("lo", "hi")]))) * c(0.97, 1.03)
xt    <- c(0.5, 0.6, 0.7, 0.8, 0.9, 1, 1.1, 1.25, 1.5, 1.75); xt <- xt[xt >= xl[1] & xt <= xl[2]]
print(lapply(setNames(mets6, mets6), function(m) round(OR(m), 3)))
pdf(file.path(fig_dir, "fig_sel_forest.pdf"), width = 7.5, height = 6.4, pointsize = 10)
par(oma = c(1.8, 0, 0, 0), mgp = c(2, 0.55, 0), tcl = -0.3, las = 1)
layout(matrix(1:6, 2, byrow = TRUE), widths = c(2.0, 1, 1))
for (j in seq_along(mets6)) {
  b <- OR(mets6[j]); left <- j %in% c(1, 4)
  par(mar = c(2.4, if (left) 10.5 else 0.6, 2, 0.6))
  plot(NA, xlim = xl, ylim = range(y) + c(-0.6, 0.6), log = "x", axes = FALSE, xlab = "", ylab = "")
  abline(v = 1, col = "grey75")
  segments(b[, "lo"], y, b[, "hi"], y, col = fcol, lwd = 1.6)
  points(b[, "est"], y, pch = 16, col = fcol)
  axis(1, at = xt)
  if (left) axis(2, at = y, labels = flabs, tick = FALSE)
  mtext(tits[j], side = 3, line = 0.4)
}
mtext("Odds ratio (log scale)", side = 1, outer = TRUE, line = 0.5)
dev.off()

#### 5. fig_sel_gap: gap between the blocks (effect-size minus study rate), by dose ####
## Gap per condition = ES rate minus Study rate, percentage points: the outcome of the block-gap
## models (Appendix tab:sel-gap). Each point averages the nine cells at n_j x dose x tau2_total.
tau  <- c(0.01, 0.04, 0.16)
gaps <- list(sens = 100 * (dep$sensitivity_ES - dep$sensitivity_Study),
             spec = 100 * (dep$specificity_ES - dep$specificity_Study))
G <- lapply(gaps, function(g) tapply(g, list(dep$n_j, dep$rho_e, dep$tau2_total), mean))
lapply(G, function(a) round(a, 1))   # values quoted in the text
ylims <- list(sens = c(0, 46), spec = c(-21, 0))
heads <- c(sens = "Sensitivity gap (points)", spec = "Specificity gap (points)")
pdf(file.path(fig_dir, "fig_sel_gap.pdf"), width = 7.5, height = 5.8, pointsize = 10)
par(mfrow = c(2, 3), mar = c(2.6, 3.2, 1.8, 1.0), oma = c(2.0, 3.0, 3.2, 0.8),
    mgp = c(2, 0.55, 0), tcl = -0.3, las = 1)
for (g in names(G)) for (t in seq_along(tau)) {
  M <- G[[g]][, , as.character(tau[t])]
  plot(NA, xlim = c(-0.03, 0.83), ylim = ylims[[g]], axes = FALSE, xlab = "", ylab = "")
  abline(h = 0, col = "grey80")
  for (i in seq_along(nj))
    lines(dose, M[as.character(nj[i]), as.character(dose)], type = "b",
          col = cols[i], lty = ltys[i], pch = pchs[i], lwd = 1.8, cex = 1.1)
  axis(1, at = dose, labels = c("0", "0.2", "0.5", "0.8"))
  axis(2, labels = t == 1); box(bty = "l")
  if (g == "sens") mtext(bquote(tau[total]^2 == .(tau[t])), side = 3, line = 0.4)
  if (t == 1) mtext(heads[g], side = 2, line = 2.4, las = 0, font = 2)
}
mtext(expression(rho[e]), side = 1, outer = TRUE, line = 0.7)
top_legend()
dev.off()