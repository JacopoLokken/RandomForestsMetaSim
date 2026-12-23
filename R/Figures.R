# Figures of the manuscript. Run after R/05_Analysis.R, in the same R session.

fig_dir <- "R/Figures"
dir.create(fig_dir, showWarnings = FALSE)

# One colour, line type and symbol per n_j (3, 5, 10)
pal    <- c(blue = "#2a78d6", orange = "#eb6834", green = "#1baf7a")
cols   <- unname(pal)
ltys   <- c(3, 2, 1)
pchs   <- c(16, 17, 15)
nj     <- c(3, 5, 10)
dose   <- c(0, 0.2, 0.5, 0.8)
tau    <- c(0.01, 0.04, 0.16)
nj_lab <- sapply(nj, function(v) as.expression(bquote(n[j] == .(v))))
blocks <- c(ES = "Effect-size moderators", Study = "Study moderators")

# n_j legend across the top of the page
top_legend <- function() {
  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  plot.new()
  legend("top", legend = nj_lab, col = cols, lty = ltys, pch = pchs, lwd = 1.8, cex = 1.3, pt.cex = 1.3,
         horiz = TRUE, bty = "n", seg.len = 3, x.intersp = 0.6, inset = 0.005)
}
# One line per n_j; M has n_j in rows and rho_e in columns
nj_lines <- function(M) for (i in seq_along(nj))
  lines(dose, M[i, ], type = "b", col = cols[i], lty = ltys[i], pch = pchs[i], lwd = 1.8, cex = 1.1)

#### fig_prediction: change in mean R2_OOB and SD ratio ####
pdf(file.path(fig_dir, "fig_prediction.pdf"), width = 7.5, height = 5.8, pointsize = 10)
par(mfrow = c(2, 3), mar = c(2.6, 3.2, 1.8, 1.0), oma = c(2.0, 2.8, 3.2, 0.8),
    mgp = c(2, 0.55, 0), tcl = -0.3, las = 1)
for (row in 1:2) for (t in seq_along(tau)) {
  if (row == 1) {
    M <- cbind(0, pred_change[, , t]); ylim <- c(-22, 0); logy <- "";  ref_line <- 0; yt <- seq(-20, 0, 5)
  } else {
    M <- cbind(1, pred_ratio[, , t]);  ylim <- c(1, 2.4); logy <- "y"; ref_line <- 1; yt <- c(1, 1.25, 1.5, 2)
  }
  plot(NA, xlim = c(-0.03, 0.83), ylim = ylim, log = logy, axes = FALSE, xlab = "", ylab = "")
  abline(h = ref_line, col = "grey80")
  nj_lines(M)
  axis(1, at = dose, labels = c("0", "0.2", "0.5", "0.8"))
  axis(2, at = yt, labels = if (t == 1) yt else FALSE)
  box(bty = "l")
  if (row == 1) mtext(bquote(tau[total]^2 == .(tau[t])), side = 3, line = 0.4)
}
mtext(expression("Change in mean " * R[OOB]^2 * ", % of " * R[pop]^2),
      side = 2, outer = TRUE, at = 0.75, line = 0.8, las = 0)
mtext("SD ratio", side = 2, outer = TRUE, at = 0.25, line = 0.8, las = 0)
mtext(expression(rho[e]), side = 1, outer = TRUE, line = 0.7)
top_legend()
dev.off()

#### fig_pred_dist: R2_OOB of the 1000 datasets of one condition, rho_e = 0 and 0.8 ####
cell <- design$k == 40 & design$n_j == 5 & design$tau2_total == 0.04 & design$sparsity == "moderate"
id0 <- design$condition_id[cell & design$rho_e == 0]
id8 <- design$condition_id[cell & design$rho_e == 0.8]
x0  <- ok$r2_oob[ok$condition_id == id0]
x8  <- ok$r2_oob[ok$condition_id == id8]
r2p <- ok$r2_max_analytic[ok$condition_id == id0][1]
print(round(rbind(rho0 = c(mean = mean(x0), sd = sd(x0)), rho8 = c(mean(x8), sd(x8))), 3))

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

#### fig_pred_split: R2_pop split into recovered, lost from rho_e = 0, lost already at rho_e = 0 ####
grp <- function(x) 100 * c(sum(x$mean), sum(x$mean0 - x$mean), sum(x$r2_pop - x$mean0)) / sum(x$r2_pop)
c2 <- contr[contr$rho_e == 0.2, ]
S  <- cbind(100 * c(sum(c2$mean0), 0, sum(c2$r2_pop - c2$mean0)) / sum(c2$r2_pop),
            sapply(split(contr, contr$rho_e), grp),
            do.call(cbind, lapply(factors, function(f) sapply(split(c8, c8[[f]]), grp))))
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
abline(h = mean(bp[12:13]), col = "grey70", lty = 2)
axis(1, at = seq(0, 100, 20))
axis(2, at = bp, labels = labs[ord], tick = FALSE, line = -0.6)
mtext(expression("% of " * R[pop]^2), side = 1, line = 2.1)
legend("top", inset = c(0, -0.09), xpd = NA, horiz = TRUE, bty = "n", fill = cols3, border = "white",
       legend = c("Recovered", expression("Lost from " * rho[e] == 0), expression("Lost already at " * rho[e] == 0)))
dev.off()

#### fig_sel_rates and fig_sel_recovery: selection measures (%) against rho_e, by block ####
nj_means <- function(v) 100 * tapply(dep[[v]], list(dep$n_j, dep$rho_e), mean, na.rm = TRUE)
dose_panel <- function(v, ylim) {
  yt <- pretty(ylim, 4); yt <- yt[yt >= ylim[1] & yt <= ylim[2]]
  plot(NA, xlim = c(-0.03, 0.83), ylim = ylim, axes = FALSE, xlab = "", ylab = "")
  nj_lines(nj_means(v))
  axis(1, at = dose, labels = c("0", "0.2", "0.5", "0.8")); axis(2, at = yt); box(bty = "l")
}
# Same y range for both blocks
y_range <- function(stem) {
  v <- unlist(lapply(names(blocks), function(B) nj_means(paste0(stem, B))))
  range(v) + c(-1, 1) * 0.08 * diff(range(v))
}
sel_figure <- function(file, stems, heads, yr, width) {
  pdf(file.path(fig_dir, file), width = width, height = 5.8, pointsize = 10)
  par(mfrow = c(2, length(stems)), mar = c(2.6, 3.2, 1.8, 1.0), oma = c(2.0, 3.0, 3.2, 0.8),
      mgp = c(2, 0.55, 0), tcl = -0.3, las = 1)
  for (B in names(blocks)) for (j in seq_along(stems)) {
    dose_panel(paste0(stems[j], B), yr[[j]])
    if (B == "ES") mtext(heads[j], side = 3, line = 0.4)
    if (j == 1) mtext(blocks[B], side = 2, line = 2.4, las = 0, font = 2)
  }
  mtext(expression(rho[e]), side = 1, outer = TRUE, line = 0.7)
  top_legend()
  dev.off()
}
# FDR on a wider axis, so a 1-point change does not look large
sel_figure("fig_sel_rates.pdf", c("sensitivity_", "specificity_", "fdr_"),
           c("Sensitivity (%)", "Specificity (%)", "False discovery rate (%)"),
           list(y_range("sensitivity_"), y_range("specificity_"), c(10, 35)), width = 7.5)
sel_figure("fig_sel_recovery.pdf", c("all_true_", "no_noise_"),
           c("Every true moderator kept (%)", "No noise moderator kept (%)"),
           list(y_range("all_true_"), y_range("no_noise_")), width = 6.5)

#### fig_sel_forest: odds ratios of the pooled models for the six rates ####
terms <- c("intrcpt", "factor(rho_e)0.5", "factor(rho_e)0.8", "factor(n_j)5", "factor(n_j)10",
           "factor(tau2_total)0.04", "factor(tau2_total)0.16", "factor(k)40", "factor(k)100",
           "factor(sparsity)moderate", "factor(sparsity)sparse")
flabs <- c(expression(rho[e] == 0.2 ~ "(base cell)"), expression(rho[e] == 0.5 ~ "(beyond 0.2)"),
           expression(rho[e] == 0.8 ~ "(beyond 0.2)"), expression(n[j] == 5 ~ "vs 3"),
           expression(n[j] == 10 ~ "vs 3"), expression(tau[total]^2 == 0.04 ~ "vs 0.01"),
           expression(tau[total]^2 == 0.16 ~ "vs 0.01"), expression(k == 40 ~ "vs 20"),
           expression(k == 100 ~ "vs 20"), "Moderate vs dense", "Sparse vs dense")
steps <- c(0, 1.6, 1, 1.6, 1, 1.6, 1, 1.6, 1, 1.6, 1)             # gaps between factor groups
y     <- max(cumsum(steps)) - cumsum(steps)
fcol  <- ifelse(grepl("n_j|tau2", terms), pal["blue"], "black")   # focal factors in blue
mets6 <- c("Sensitivity, ES" = "sensitivity_ES", "Specificity, ES" = "specificity_ES", "FDR, ES" = "fdr_ES",
           "Sensitivity, Study" = "sensitivity_Study", "Specificity, Study" = "specificity_Study",
           "FDR, Study" = "fdr_Study")
OR <- lapply(mets6, function(m) {
  r <- fits[[m]]$add
  b <- exp(cbind(est = r$beta[, 1], lo = r$ci.lb, hi = r$ci.ub)); rownames(b) <- rownames(r$beta)
  b[terms, ]
})
xl <- range(unlist(lapply(OR, function(b) b[, c("lo", "hi")]))) * c(0.97, 1.03)
xt <- c(0.5, 0.6, 0.7, 0.8, 0.9, 1, 1.1, 1.25, 1.5, 1.75); xt <- xt[xt >= xl[1] & xt <= xl[2]]

pdf(file.path(fig_dir, "fig_sel_forest.pdf"), width = 7.5, height = 6.4, pointsize = 10)
par(oma = c(1.8, 0, 0, 0), mgp = c(2, 0.55, 0), tcl = -0.3, las = 1)
layout(matrix(1:6, 2, byrow = TRUE), widths = c(2.0, 1, 1))
for (j in seq_along(OR)) {
  b <- OR[[j]]; left <- j %in% c(1, 4)
  par(mar = c(2.4, if (left) 10.5 else 0.6, 2, 0.6))
  plot(NA, xlim = xl, ylim = range(y) + c(-0.6, 0.6), log = "x", axes = FALSE, xlab = "", ylab = "")
  abline(v = 1, col = "grey75")
  segments(b[, "lo"], y, b[, "hi"], y, col = fcol, lwd = 1.6)
  points(b[, "est"], y, pch = 16, col = fcol)
  axis(1, at = xt)
  if (left) axis(2, at = y, labels = flabs, tick = FALSE)
  mtext(names(OR)[j], side = 3, line = 0.4)
}
mtext("Odds ratio (log scale)", side = 1, outer = TRUE, line = 0.5)
dev.off()

#### fig_sel_gap: effect-size rate minus study rate, percentage points ####
gaps <- list(sens = 100 * (dep$sensitivity_ES - dep$sensitivity_Study),
             spec = 100 * (dep$specificity_ES - dep$specificity_Study))
G <- lapply(gaps, function(g) tapply(g, list(dep$n_j, dep$rho_e, dep$tau2_total), mean))
print(lapply(G, round, 1))
ylims <- list(sens = c(0, 46), spec = c(-21, 0))
heads <- c(sens = "Sensitivity gap (points)", spec = "Specificity gap (points)")

pdf(file.path(fig_dir, "fig_sel_gap.pdf"), width = 7.5, height = 5.8, pointsize = 10)
par(mfrow = c(2, 3), mar = c(2.6, 3.2, 1.8, 1.0), oma = c(2.0, 3.0, 3.2, 0.8),
    mgp = c(2, 0.55, 0), tcl = -0.3, las = 1)
for (g in names(G)) for (t in seq_along(tau)) {
  plot(NA, xlim = c(-0.03, 0.83), ylim = ylims[[g]], axes = FALSE, xlab = "", ylab = "")
  abline(h = 0, col = "grey80")
  nj_lines(G[[g]][, , t])
  axis(1, at = dose, labels = c("0", "0.2", "0.5", "0.8"))
  axis(2, labels = t == 1); box(bty = "l")
  if (g == "sens") mtext(bquote(tau[total]^2 == .(tau[t])), side = 3, line = 0.4)
  if (t == 1) mtext(heads[g], side = 2, line = 2.4, las = 0, font = 2)
}
mtext(expression(rho[e]), side = 1, outer = TRUE, line = 0.7)
top_legend()
dev.off()
