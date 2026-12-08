# =============================================================================
# QQ figure for the Sigma-calibration experiment.
#
#   Rscript plot_calibration.R [outdir] [r1 r2 r3]
#
# Reads calibration_sigma_raw.csv (written by calibration_sigma.R) and draws a
# 3 x 3 panel of QQ plots of null p-values against the uniform expectation:
#
#     columns : coordinate   intercept | context 1 (beta = 0) | context 2
#     rows    : Sigma/V ratio   r = 0   |        r = 1         |   r = 4
#
# Only NULL-GENE tests are plotted. Tests at the causal SNP of a causal gene are
# excluded wherever the true effect is nonzero, and null SNPs inside causal
# genes are excluded too, because the null-lock absorbs real signal there and
# that is a separate question from Sigma misspecification.
#
# Base R graphics only.
# =============================================================================

args   <- commandArgs(trailingOnly = TRUE)
outdir <- if (length(args) >= 1) args[1] else "../docs/assets/benchmark" # Run this script at eqtl_methods_z/R/
rsel   <- if (length(args) >= 4) as.numeric(args[2:4]) else c(0, 1, 4)
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

d <- read.csv("calibration_sigma_raw.csv", stringsAsFactors = FALSE)
d <- d[!d$is_true & d$null_gene, ]          # clean nulls only

arms     <- c("intercept", "scalar_V", "diag")
arm_lab  <- c("1  random intercept", "2  scalar x V", "3  free diagonal (DELTA)")
# Okabe-Ito colourblind-safe trio.  Avoid red/green (deuteranopia) and pure
# yellow (too light for small points on white); these three stay distinct under
# both deuteranopia and protanopia.
arm_col  <- c(intercept = "#D55E00",   # vermillion
              scalar_V  = "#009E73",   # bluish green
              diag      = "#0072B2")   # blue
# Redundant encoding: the three series overlap heavily in the upper rows, so
# colour alone is not enough.
arm_pch  <- c(intercept = 16, scalar_V = 17, diag = 15)
coord_lab <- c("intercept  (main effect)",
               "context 1  (true effect = 0)",
               "context 2  (signal coordinate)")

lambda_gc <- function(p) {
  p <- p[is.finite(p) & p > 0]
  if (length(p) < 20L) return(NA_real_)
  stats::median(qchisq(p, 1, lower.tail = FALSE)) / qchisq(0.5, 1)
}

png(file.path(outdir, "fig_qq_sigma.png"), width = 1500, height = 1500, res = 150)
# mar[2] widened and the row label pushed out to line 4.1: at the previous
# settings the Sigma/V row label collided with the y-axis title in column 1.
op <- par(mfrow = c(3, 3), mar = c(4.0, 5.2, 2.4, 0.8), mgp = c(2.6, 0.8, 0),
          oma = c(0, 1.0, 1.6, 0))

for (r in rsel) {
  dr <- d[abs(d$ratio - r) < 1e-8, ]
  r_ach <- if (nrow(dr)) round(dr$r_ach[1], 2) else NA
  for (k in 1:3) {
    dk <- dr[dr$coord == k, ]
    # axis range from the data, with a floor so panels stay comparable
    mx <- max(4, ceiling(max(vapply(arms, function(a) {
      p <- dk$p[dk$arm == a]; p <- p[is.finite(p) & p > 0]
      if (!length(p)) 0 else -log10(min(p))
    }, numeric(1)))))
    ne <- max(vapply(arms, function(a) sum(dk$arm == a), numeric(1)))
    plot(NA, xlim = c(0, -log10(1 / (ne + 1))), ylim = c(0, mx),
         xlab = expression(expected~-log[10]~p),
         ylab = expression(observed~-log[10]~p))

    # pointwise 95% band under the uniform null
    nn <- seq_len(ne)
    ex <- -log10(nn / (ne + 1))
    lo <- -log10(qbeta(0.975, nn, ne - nn + 1))
    hi <- -log10(qbeta(0.025, nn, ne - nn + 1))
    polygon(c(ex, rev(ex)), c(lo, rev(hi)), col = "grey88", border = NA)
    abline(0, 1, col = "grey35", lty = 2)

    labs <- character(0)
    for (a in arms) {
      p <- dk$p[dk$arm == a]; p <- sort(p[is.finite(p) & p > 0])
      if (!length(p)) next
      n <- length(p)
      points(-log10(seq_len(n) / (n + 1)), -log10(p),
             col = arm_col[a], pch = arm_pch[a], cex = 0.5)
      labs <- c(labs, sprintf("%s  \u03bb=%.2f",
                              arm_lab[match(a, arms)], lambda_gc(p)))
    }
    legend("topleft", bty = "n", cex = 0.72, pch = arm_pch[arms],
           col = arm_col[arms], legend = labs)
    if (r == rsel[1]) mtext(coord_lab[k], side = 3, line = 0.5, cex = 0.8, font = 2)
    if (k == 1) mtext(bquote(Sigma/V ~ "=" ~ .(r_ach)), side = 2, line = 4.1,
                      cex = 0.85, font = 2)
  }
}
mtext("Null p-values: effect of mis-modelling the biological covariance",
      outer = TRUE, side = 3, line = 0.2, cex = 0.95, font = 2)
par(op)
invisible(dev.off())
cat("wrote", file.path(outdir, "fig_qq_sigma.png"), "\n")
