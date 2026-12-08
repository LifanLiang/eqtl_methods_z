# =============================================================================
# CALIBRATION : what does ignoring the biological covariance Sigma cost?
#
#   Rscript calibration_sigma.R            # full grid (slow, see runtime note)
#   Rscript calibration_sigma.R quick      # small grid, run this first
#
# THREE TREATMENTS OF Sigma, identical in every other respect.  All share one
# Stage 1, one nuisance design and one set of genotypes, so the ONLY difference
# is how the donor-level biological covariance is modelled:
#
#   (1) intercept   Sigma = diag(sigma_0^2, 0, ..., 0).  A donor random
#                   INTERCEPT only: donors differ in baseline expression but are
#                   assumed identical in their CONTEXT RESPONSE.  The
#                   random-intercept / Nathan-et-al-PME design.
#
#   (2) scalar_V    Sigma_d = phi * V_d.  Context random effects are present but
#                   get ONE variance component multiplied by a fixed shape taken
#                   from the context design.  The CellRegMap / CASTIE design:
#                   the shape of the biological covariance is assumed, and only
#                   its overall scale is estimated.
#
#   (3) diag        Sigma = diag(sigma_0^2, ..., sigma_K^2), estimated freely by
#                   REML.  The DELTA design: each coordinate gets its own
#                   biological variance, measured rather than assumed.
#
# SWEPT QUANTITY.  The biological slope variance relative to the within-donor
# sampling variance,
#       r = mean(Sigma_kk for context coordinates) / mean(diag(V_d))
# r = 0 reproduces arm 1's assumption exactly, so all three arms must agree
# there; as r grows, arms 1 and 2 are increasingly misspecified.  The achieved r
# is MEASURED from a pilot Stage 1 rather than assumed, and reported.
#
# WHAT IS REPORTED
#   lambda_k   genomic-control inflation, median(chi^2_1)/0.4549, per coordinate,
#              computed on null tests only.  >1 is anti-conservative.
#   typeI_k    fraction of null tests with p < 0.05, per coordinate.
#   FDR_BH     empirical false discovery proportion among tests declared at
#              Benjamini-Hochberg q < 0.05, on the signal coordinate.
#   power_BH   fraction of true signals declared at BH q < 0.05.
#
# A true positive is (causal gene) x (causal SNP) on the signal coordinate.
# Cis-SNPs are drawn independently, so there is no LD and every other SNP in a
# causal gene's window is a genuine null -- which makes FDR well defined but
# also makes it OPTIMISTIC relative to a real cis-window.
#
# SETTING: OneK1K B-cell scale.  D = 982 donors, ~100 cells per donor, cells per
# donor NOT varied.
#
# Requires: RTMB.
# =============================================================================

source("delta_nb_sim.R")

SIG_COORD <- 3L      # context 2: the coordinate carrying beta = 0.35

.lambda_gc <- function(p) {
  p <- p[is.finite(p) & p > 0]
  if (length(p) < 20L) return(NA_real_)
  median(qchisq(p, df = 1, lower.tail = FALSE)) / qchisq(0.5, 1)
}

# Fit the three arms for one gene and return p-values over the whole cis-window.
.fit_arms <- function(s1, g, Zmat, Gmat) {
  sl <- gene_slice(s1, g)
  if (length(sl$donors) < 50L) return(NULL)
  Zd <- Zmat[sl$donors, , drop = FALSE]
  Gd <- Gmat[sl$donors, , drop = FALSE]
  out <- list()

  for (arm in c("intercept", "scalar_V", "diag")) {
    W <- if (arm == "scalar_V") {
      nl <- tryCatch(nulllock_scalarV(sl$Theta, sl$V, Zd), error = function(e) NULL)
      if (is.null(nl)) NULL else nl$W_list
    } else {
      nl <- tryCatch(nulllock_reml(sl$Theta, sl$V, Zd, structure = arm),
                     error = function(e) NULL)
      if (is.null(nl)) NULL else build_W_list(nl$Sigma, sl$V)
    }
    if (is.null(W)) next
    scr <- tryCatch(stage2_screen(sl$Theta, W, Zd, Gd), error = function(e) NULL)
    if (is.null(scr)) next
    K1 <- nrow(sl$Theta); S <- ncol(Gd)
    out[[length(out) + 1L]] <- data.frame(
      arm = arm, gene = g,
      snp = rep(seq_len(S), each = K1), coord = rep(seq_len(K1), times = S),
      est = as.vector(scr$beta), se = as.vector(scr$se),
      p = as.vector(scr$pval_context), stringsAsFactors = FALSE)
  }
  if (!length(out)) NULL else do.call(rbind, out)
}

# -----------------------------------------------------------------------------
run_calibration <- function(ratio_grid = c(0, 0.25, 0.5, 1, 2, 4),
                            D = 982L, K = 2L, cells = 100L,
                            G = 120L, n_causal = 60L, S_snps = 20L,
                            beta = c(0.12, 0.0, 0.12),
                            sd_intercept = 0.50, alpha_true = 0.25,
                            base_rate = 1.2, seed0 = 4242L, verbose = TRUE) {

  # ---- pilot: measure the sampling variance V at these settings -------------
  if (verbose) message("pilot Stage 1 (to calibrate the Sigma/V ratio) ...")
  pil <- simulate_delta_nb(D = D, K = K, G = 4L, n_causal = 0L, S_snps = 2L,
                           n_cells_mean = cells, n_cells_floor = 0L,
                           beta = rep(0, K + 1L),
                           sigma_sd = c(sd_intercept, rep(0, K)),
                           sigma_cor = 0, alpha_true = alpha_true,
                           base_rate = base_rate, nZ = 0L, seed = seed0)
  s1p <- delta_stage1(pil$donor_data, K = K, dispersion = "pooled", verbose = FALSE)
  slp <- gene_slice(s1p, 1L)
  vbar <- mean(vapply(slp$V, function(V) mean(diag(V)[-1L]), numeric(1)))
  if (verbose) message(sprintf("  mean slope sampling variance V = %.4f", vbar))

  rows <- list(); raw <- list()
  for (r in ratio_grid) {
    sd_slope <- sqrt(r * vbar)
    if (verbose) message(sprintf("=== Sigma/V ratio r = %.2f (slope SD %.3f) ===",
                                 r, sd_slope))
    sim <- simulate_delta_nb(D = D, K = K, G = G, n_causal = n_causal,
                             S_snps = S_snps, n_cells_mean = cells,
                             n_cells_floor = 0L, beta = beta,
                             sigma_sd = c(sd_intercept, rep(sd_slope, K)),
                             sigma_cor = 0, alpha_true = alpha_true,
                             base_rate = base_rate, nZ = 0L, seed = seed0 + 1L)
    s1 <- delta_stage1(sim$donor_data, K = K, dispersion = "pooled",
                       verbose = FALSE)
    # achieved ratio, measured on the actual run
    sl1 <- gene_slice(s1, 1L)
    vb  <- mean(vapply(sl1$V, function(V) mean(diag(V)[-1L]), numeric(1)))
    r_ach <- sd_slope^2 / vb

    res <- list()
    for (g in seq_len(G)) {
      if (verbose && g %% 10 == 0) message("   gene ", g, "/", G)
      res[[length(res) + 1L]] <- .fit_arms(s1, g, sim$Zmat, sim$Gmat)
    }
    res <- do.call(rbind, res)
    if (is.null(res)) next
    res$ratio   <- r
    res$r_ach   <- r_ach
    # A test is a TRUE signal wherever the true effect is nonzero at the causal
    # SNP of a causal gene -- that includes the MAIN effect coordinate whenever
    # beta[1] != 0, not just the signal coordinate.  Flagging only SIG_COORD
    # silently counts real main effects as nulls and inflates typeI_int.
    nz <- which(abs(beta[seq_len(s1$K1)]) > 0)
    res$is_true <- (res$gene <= n_causal) & (res$snp == sim$causal_snp) &
                   (res$coord %in% nz)
    # Null tests from CAUSAL genes still carry self-absorption: the lock fitted
    # Sigma under a null that the causal SNP violates.  Calibration is therefore
    # reported on NULL GENES, with causal-gene nulls kept as a separate column.
    res$null_gene <- res$gene > n_causal
    raw[[length(raw) + 1L]] <- res

    for (a in unique(res$arm)) {
      z <- res[res$arm == a, ]
      nullz <- z[!z$is_true & z$null_gene, ]          # clean nulls
      cauz  <- z[!z$is_true & !z$null_gene, ]         # nulls inside causal genes
      lam <- vapply(seq_len(s1$K1),
                    function(k) .lambda_gc(nullz$p[nullz$coord == k]), numeric(1))
      t1  <- vapply(seq_len(s1$K1),
                    function(k) mean(nullz$p[nullz$coord == k] < 0.05, na.rm = TRUE),
                    numeric(1))
      lam_c <- .lambda_gc(cauz$p[cauz$coord == SIG_COORD])
      zz  <- z[z$coord == SIG_COORD, ]
      q   <- p.adjust(zz$p, method = "BH")
      dec <- is.finite(q) & q < 0.05
      rows[[length(rows) + 1L]] <- data.frame(
        ratio = r, r_achieved = round(r_ach, 3), arm = a, npar_Sigma =
          if (a == "diag") s1$K1 else 1L,
        lambda_int = round(lam[1], 3),
        lambda_ctx1 = round(lam[2], 3),
        lambda_sig  = round(lam[SIG_COORD], 3),
        typeI_int = round(t1[1], 4), typeI_ctx1 = round(t1[2], 4),
        typeI_sig = round(t1[SIG_COORD], 4),
        lambda_sig_causalgene = round(lam_c, 3),
        FDR_BH  = round(if (sum(dec)) mean(!zz$is_true[dec]) else NA_real_, 4),
        n_declared = sum(dec),
        power_BH = round(mean(dec[zz$is_true]), 3),
        n_tests = nrow(zz), n_true = sum(zz$is_true),
        stringsAsFactors = FALSE)
    }
  }
  list(summary = do.call(rbind, rows), raw = do.call(rbind, raw),
       vbar_pilot = vbar, D = D, cells = cells, K = K, truth = beta)
}


# =============================================================================
if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (!requireNamespace("RTMB", quietly = TRUE)) stop("RTMB required.")
  cat("=================================================================\n")
  cat("Calibration: cost of mis-modelling the biological covariance Sigma\n")
  cat("  arm 1 intercept  random intercept only        (PME-style)\n")
  cat("  arm 2 scalar_V   Sigma_d = phi * V_d          (CellRegMap / CASTIE)\n")
  cat("  arm 3 diag       free diagonal Sigma          (DELTA)\n")
  cat("=================================================================\n\n")

  res <- if ("quick" %in% args)
    run_calibration(ratio_grid = c(0, 1, 4), D = 200L, G = 40L,
                    n_causal = 20L, S_snps = 10L, beta = c(0.20, 0.0, 0.20))
  else run_calibration()

  cat(sprintf("\nD = %d donors, ~%d cells/donor, K = %d contexts\n",
              res$D, res$cells, res$K))
  cat(sprintf("True effects: main %.2f | context 1 %.2f | context 2 %.2f\n",
              res$truth[1], res$truth[2], res$truth[3]))
  cat(sprintf("Pilot mean slope sampling variance V = %.4f\n\n", res$vbar_pilot))

  print(res$summary, row.names = FALSE)
  write.csv(res$summary, "calibration_sigma_summary.csv", row.names = FALSE)
  write.csv(res$raw, "calibration_sigma_raw.csv", row.names = FALSE)

  cat("\n  How to read it:\n")
  cat("   * r = 0 is the agreement check: arm 1's assumption is TRUE there, so\n")
  cat("     all three arms must give lambda ~ 1 and FDR ~ 0.05. If they do not,\n")
  cat("     the problem is upstream of the Sigma question.\n")
  cat("   * lambda_sig and typeI_sig as r grows are the headline: arm 1 denies\n")
  cat("     donor variation in context response, so that variance has nowhere to\n")
  cat("     go but the test statistic.\n")
  cat("   * Compare lambda_ctx1 against lambda_sig for arm 2. A single scalar\n")
  cat("     cannot match an anisotropic Sigma, so it should be anti-conservative\n")
  cat("     on coordinates whose true variance exceeds the fitted average and\n")
  cat("     conservative on those below it -- a BIDIRECTIONAL failure that one\n")
  cat("     coordinate alone cannot reveal.\n")
  cat("   * FDR_BH is the practical consequence. Read it beside power_BH: an arm\n")
  cat("     with higher power AND higher FDR has not found more signal, it has\n")
  cat("     moved the threshold.\n")
  cat("   * n_declared near 0 makes FDR_BH unstable; check it before quoting.\n")
  cat("   * CHECK power_BH IS NOT 1.000 EVERYWHERE. If it is, beta is too large\n")
  cat("     for this D and the conservative arms cannot be penalised -- lower it\n")
  cat("     until power lands in roughly 0.3-0.8 for the diag arm.\n")
  cat("   * lambda_* use NULL GENES only. lambda_sig_causalgene is the same\n")
  cat("     statistic on null SNPs inside causal genes, where the lock absorbed\n")
  cat("     real signal into Sigma; < 1 there is self-absorption, not a bug.\n")
  cat("  Saved calibration_sigma_{summary,raw}.csv\n")
  cat("\nDone.\n")
}
