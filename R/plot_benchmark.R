# =============================================================================
# Figures for the two-stage vs one-stage benchmark page.
#
#   Rscript plot_benchmark.R [outdir]
#
# Reads the CSVs written by delta_speed.R:
#   headtohead_equivalence_raw.csv   (per gene x SNP x coordinate, all 3 arms)
#   headtohead_speed.csv             (timings over the cells x S grid)
#
# Writes three PNGs to outdir (default docs/assets/benchmark):
#   fig1_agreement.png   arm 1 vs arm 2 -- estimates, SEs, and how the gap
#                        shrinks with cells per donor
#   fig2_lock.png        arm 3 vs arm 2 -- the cost of locking Sigma
#   fig3_speed.png       per-SNP cost vs cells, and total cost vs S
#
# Base R graphics only: no package dependencies beyond what delta_speed.R needs.
# =============================================================================

args   <- commandArgs(trailingOnly = TRUE)
outdir <- if (length(args)) args[1] else "../docs/assets/benchmark" # Run this script at eqtl_methods_z/R/
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

raw <- read.csv("headtohead_equivalence_raw.csv", stringsAsFactors = FALSE)
spd <- read.csv("headtohead_speed.csv",           stringsAsFactors = FALSE)

coord_lab <- c("main", "context 1 (null)", "context 2")
raw$clab  <- coord_lab[raw$coord]
cells_u   <- sort(unique(raw$cells))
pal       <- c("#2c7fb8", "#d95f02", "#1b9e77", "#7570b3")
cell_col  <- setNames(pal[seq_along(cells_u)], cells_u)
coord_pch <- c(16, 17, 15)

.panel_label <- function(txt)
  mtext(txt, side = 3, line = 0.4, adj = 0, font = 2, cex = 0.95)

.abline_id <- function() abline(0, 1, col = "grey40", lty = 2, lwd = 1)


# =============================================================================
# FIGURE 1 : arm 1 (one-stage) vs arm 2 (two-stage, per-SNP Sigma)
# =============================================================================
png(file.path(outdir, "fig1_agreement.png"), width = 1500, height = 540, res = 150)
par(mfrow = c(1, 3), mar = c(4.2, 4.2, 2.6, 0.8), mgp = c(2.4, 0.8, 0))

# --- A: effect estimates ----------------------------------------------------
rg <- range(c(raw$onestage_est, raw$unlock_est), na.rm = TRUE)
plot(raw$unlock_est, raw$onestage_est, type = "n", xlim = rg, ylim = rg,
     xlab = "two-stage estimate", ylab = "one-stage estimate", asp = 1)
.abline_id()
points(raw$unlock_est, raw$onestage_est,
       col = cell_col[as.character(raw$cells)],
       pch = coord_pch[raw$coord], cex = 0.9)
.panel_label("A  effect estimates")
legend("topleft", bty = "n", cex = 0.8,
       legend = paste(cells_u, "cells/donor"), col = cell_col, pch = 16)
legend("bottomright", bty = "n", cex = 0.8,
       legend = coord_lab, pch = coord_pch, col = "grey30")
r_all <- cor(raw$unlock_est, raw$onestage_est, use = "complete.obs")
mtext(sprintf("r = %.5f   max |diff| = %.1e", r_all,
              max(abs(raw$onestage_est - raw$unlock_est), na.rm = TRUE)),
      side = 1, line = -1.3, adj = 0.97, cex = 0.72)

# --- B: standard errors -----------------------------------------------------
rs <- range(c(raw$onestage_se, raw$unlock_se), na.rm = TRUE)
plot(raw$unlock_se, raw$onestage_se, type = "n", xlim = rs, ylim = rs,
     xlab = "two-stage SE", ylab = "one-stage SE", asp = 1)
.abline_id()
points(raw$unlock_se, raw$onestage_se,
       col = cell_col[as.character(raw$cells)],
       pch = coord_pch[raw$coord], cex = 0.9)
.panel_label("B  standard errors")
mtext(sprintf("mean SE ratio (1/2) = %.3f",
              mean(raw$onestage_se, na.rm = TRUE) / mean(raw$unlock_se, na.rm = TRUE)),
      side = 1, line = -1.3, adj = 0.97, cex = 0.72)

# --- C: relative disagreement shrinks with cells ----------------------------
agg <- do.call(rbind, lapply(cells_u, function(cl) {
  z <- raw[raw$cells == cl, ]
  data.frame(cells = cl,
             rel = 100 * mean(abs(z$onestage_est - z$unlock_est), na.rm = TRUE) /
               mean(abs(z$unlock_est), na.rm = TRUE))
}))
plot(agg$cells, agg$rel, log = "xy", type = "b", pch = 19, lwd = 2,
     col = pal[1], xlab = "cells per donor",
     ylab = "mean relative difference (%)")
lines(agg$cells, agg$rel[1] * (agg$cells[1] / agg$cells), lty = 3, col = "grey40")
.panel_label("C  gap vs cells per donor")
legend("topright", bty = "n", cex = 0.8, lty = c(1, 3), pch = c(19, NA),
       col = c(pal[1], "grey40"), legend = c("observed", "1 / n reference"))
invisible(dev.off())


# =============================================================================
# FIGURE 2 : arm 3 (locked Sigma) vs arm 2 (per-SNP Sigma)
# =============================================================================
png(file.path(outdir, "fig2_lock.png"), width = 1500, height = 540, res = 150)
par(mfrow = c(1, 3), mar = c(4.2, 4.2, 2.6, 0.8), mgp = c(2.4, 0.8, 0))
cls_col <- c("TRUE" = "#d95f02", "FALSE" = "#2c7fb8")

# --- A: SEs, causal vs null SNPs -------------------------------------------
rs <- range(c(raw$lock_se, raw$unlock_se), na.rm = TRUE)
plot(raw$unlock_se, raw$lock_se, type = "n", xlim = rs, ylim = rs,
     xlab = "SE, per-SNP Sigma (arm 2)", ylab = "SE, locked Sigma (arm 3)", asp = 1)
.abline_id()
points(raw$unlock_se, raw$lock_se, col = cls_col[as.character(raw$causal)],
       pch = coord_pch[raw$coord], cex = 0.9)
.panel_label("A  standard errors")
legend("topleft", bty = "n", cex = 0.8, pch = 16, col = cls_col[c("TRUE", "FALSE")],
       legend = c("causal SNP", "null SNPs"))

# --- B: SE ratio by coordinate ---------------------------------------------
rat <- raw$lock_se / raw$unlock_se
grp <- interaction(raw$coord, raw$causal, drop = TRUE, lex.order = TRUE)
bx <- boxplot(rat ~ grp, plot = FALSE)
plot(NA, xlim = c(0.5, length(bx$names) + 0.5),
     ylim = range(c(0.98, rat), na.rm = TRUE), xaxt = "n",
     xlab = "", ylab = "SE ratio, locked / per-SNP")
abline(h = 1, col = "grey40", lty = 2)
for (i in seq_along(bx$names)) {
  lv <- strsplit(bx$names[i], "\\.")[[1]]
  k  <- as.integer(lv[1]); cz <- lv[2]
  y  <- rat[raw$coord == k & as.character(raw$causal) == cz]
  points(jitter(rep(i, length(y)), amount = 0.14), y,
         col = cls_col[cz], pch = coord_pch[k], cex = 0.85)
  segments(i - 0.28, mean(y, na.rm = TRUE), i + 0.28, mean(y, na.rm = TRUE), lwd = 2)
}
axis(1, at = seq_along(bx$names),
     labels = vapply(bx$names, function(s) {
       lv <- strsplit(s, "\\.")[[1]]
       paste0(c("main", "ctx1", "ctx2")[as.integer(lv[1])], "\n",
              if (lv[2] == "TRUE") "causal" else "null")
     }, character(1)), cex.axis = 0.75, padj = 0.5)
.panel_label("B  SE ratio by coordinate")

# --- C: p-values ------------------------------------------------------------
lu <- -log10(pmax(raw$unlock_p, 1e-300)); ll <- -log10(pmax(raw$lock_p, 1e-300))
rp <- range(c(lu, ll), na.rm = TRUE)
plot(lu, ll, type = "n", xlim = rp, ylim = rp,
     xlab = expression(-log[10]~p~", per-SNP Sigma"),
     ylab = expression(-log[10]~p~", locked Sigma"), asp = 1)
.abline_id()
points(lu, ll, col = cls_col[as.character(raw$causal)],
       pch = coord_pch[raw$coord], cex = 0.9)
.panel_label("C  p-values")
mtext(sprintf("r = %.4f", cor(lu, ll, use = "complete.obs")),
      side = 1, line = -1.3, adj = 0.97, cex = 0.72)
invisible(dev.off())


# =============================================================================
# FIGURE 3 : speed
#
# Legends live in a SHARED STRIP BELOW the panels, never inside the plot region.
# In panel A the orange and blue series are near-horizontal, so an in-panel
# legend lands directly on top of them; in panel B the locked (blue) lines are
# flat and low, so "bottomright" collides with them.
# =============================================================================
png(file.path(outdir, "fig3_speed.png"), width = 1250, height = 640, res = 150)
layout(matrix(c(1, 2, 3, 3), nrow = 2, byrow = TRUE), heights = c(1, 0.26))
par(mar = c(4.0, 4.6, 2.6, 0.8), mgp = c(2.6, 0.8, 0))
arm_col <- c(one = "#c0392b", un = "#d95f02", lk = "#2c7fb8")
arm_pch <- c(one = 19, un = 17, lk = 15)
arm_leg <- c("1  one-stage (refit per SNP)",
             "2  two-stage, per-SNP Sigma",
             "3  two-stage, locked (GEMM screen)")

# decade ticks with 10^k labels, plus unlabelled minor ticks
.log_axis <- function(side, lo, hi) {
  k <- seq(floor(log10(lo)), ceiling(log10(hi)))
  axis(side, at = 10^k, labels = parse(text = paste0("10^", k)), las = 1)
  axis(side, at = as.vector(outer(2:9, 10^k)), labels = FALSE, tcl = -0.25)
}

# --- A: per-SNP cost vs cells per donor ------------------------------------
u  <- spd[!duplicated(spd$cells), ]; u <- u[order(u$cells), ]
sc <- spd[spd$S == max(spd$S), ];    sc <- sc[order(sc$cells), ]
ps_lk <- sc$lk_screen_s / max(spd$S)
yr <- range(c(ps_lk, u$un_perSNP_s, u$os_perSNP_s), na.rm = TRUE)
plot(NA, log = "xy", xlim = range(u$cells) * c(0.85, 1.18),
     ylim = yr * c(0.35, 3), xlab = "cells per donor",
     ylab = "seconds per SNP", xaxt = "n", yaxt = "n")
abline(h = 10^seq(-7, 3), col = "grey92")
.log_axis(2, yr[1] * 0.35, yr[2] * 3)
axis(1, at = u$cells, labels = u$cells)
box()
lines(u$cells,  u$os_perSNP_s, type = "b", pch = arm_pch[["one"]], lwd = 2,
      col = arm_col[["one"]], cex = 1.1)
lines(u$cells,  u$un_perSNP_s, type = "b", pch = arm_pch[["un"]],  lwd = 2,
      col = arm_col[["un"]],  cex = 1.1)
lines(sc$cells, ps_lk,         type = "b", pch = arm_pch[["lk"]],  lwd = 2,
      col = arm_col[["lk"]],  cex = 1.1)
mtext("A  per-SNP cost", side = 3, line = 0.5, adj = 0, font = 2, cex = 0.95)
nn <- length(u$cells)
text(u$cells[nn], u$os_perSNP_s[nn] * 2.6, "grows with cells",
     col = arm_col[["one"]], cex = 0.68, adj = 1)
text(u$cells[nn], u$un_perSNP_s[nn] * 2.6, "flat",
     col = arm_col[["un"]], cex = 0.68, adj = 1)

# --- B: total cost per gene vs S -------------------------------------------
yr2 <- range(c(spd$lk_total_s, spd$os_total_s), na.rm = TRUE)
plot(NA, log = "xy", xlim = range(spd$S), ylim = yr2 * c(0.5, 2.5),
     xlab = "cis-SNPs (S)", ylab = "seconds per gene", xaxt = "n", yaxt = "n")
abline(h = 10^seq(-3, 6), col = "grey92")
.log_axis(2, yr2[1] * 0.5, yr2[2] * 2.5)
axis(1, at = sort(unique(spd$S)), labels = sort(unique(spd$S)))
box()
lt <- setNames(seq_along(cells_u), cells_u)
for (cl in cells_u) {
  z <- spd[spd$cells == cl, ]; z <- z[order(z$S), ]
  lines(z$S, z$os_total_s, lwd = 2, lty = lt[[as.character(cl)]], col = arm_col[["one"]])
  lines(z$S, z$un_total_s, lwd = 2, lty = lt[[as.character(cl)]], col = arm_col[["un"]])
  lines(z$S, z$lk_total_s, lwd = 2, lty = lt[[as.character(cl)]], col = arm_col[["lk"]])
}
mtext("B  total cost per gene", side = 3, line = 0.5, adj = 0, font = 2, cex = 0.95)

# --- shared legend strip ----------------------------------------------------
par(mar = c(0, 0, 0, 0)); plot.new()
legend("left", bty = "n", cex = 0.82, lwd = 2, seg.len = 2.2,
       col = arm_col[c("one", "un", "lk")], pch = arm_pch[c("one", "un", "lk")],
       legend = arm_leg, title = "method", title.adj = 0, y.intersp = 1.15)
legend("right", bty = "n", cex = 0.82, lwd = 2, seg.len = 2.6, lty = lt,
       col = "grey25", legend = paste(cells_u, "cells/donor"),
       title = "panel B line type", title.adj = 0, y.intersp = 1.15)
invisible(dev.off())


cat("wrote:\n  ", file.path(outdir, c("fig1_agreement.png", "fig2_lock.png",
                                      "fig3_speed.png")), sep = "\n  ")
cat("\n")