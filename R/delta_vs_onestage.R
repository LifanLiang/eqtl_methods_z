# =============================================================================
# DELTA : two-stage vs one-stage NB mixed model
#
#   Rscript delta_vs_onestage.R              # equivalence + speed
#   Rscript delta_vs_onestage.R equiv        # equivalence only
#   Rscript delta_vs_onestage.R speed        # speed only
#
# Diagonal Sigma is used BOTH as the generative truth (sigma_cor = 0) and as
# the working structure in every arm, so the comparison is architecture only.
# nZ = 0 so the fixed and random structures are exactly equivalent.
#
# THREE ARMS.  The decomposition matters, because "two-stage vs one-stage"
# conflates two separate things:
#
#   twostage_lock    Sigma estimated ONCE per gene under beta = 0 and reused
#                    for every SNP.  This is the production estimator.
#   twostage_unlock  Sigma re-estimated jointly with [b, beta] at EVERY SNP.
#                    Same architecture, no lock.
#   onestage         Full NB-GLMM: alpha, Sigma and the fixed effects all
#                    estimated jointly from cell-level counts (RTMB Laplace).
#
#   twostage_unlock vs onestage   -> is the TWO-STAGE ARCHITECTURE equivalent?
#                                    (expect agreement on estimates and p)
#   twostage_lock vs twostage_unlock -> what does the LOCK cost?
#                                    (expect agreement on NULL SNPs, and a
#                                     conservative SE on CAUSAL SNPs, since the
#                                     causal genotype injects slope variance the
#                                     null model must absorb into Sigma)
#
# Reporting them separately keeps an expected, deliberate conservatism from
# being mistaken for a failure of the architecture.
#
# FAIRNESS NOTES
#   * The one-stage arm is WARM-STARTED from the Stage 1 output, so a
#     convergence or speed gap cannot be blamed on initialisation.  This makes
#     the speed comparison conservative, i.e. favourable to the one-stage arm.
#   * The one-stage arm defaults to ML for the variance components while the
#     two-stage null-lock is REML.  Set onestage_reml = TRUE to match; at
#     D >= 100 with q = 3 the difference in Sigma is a fraction of a percent.
#
# Requires: RTMB.  Source order below pulls in delta_nb.R and delta_onestage.R.
# =============================================================================

source("~/eqtl_methods_z/R/delta_nb_sim.R")     # generator + fit_gene_snp; checks are guarded off


# -----------------------------------------------------------------------------
# UNLOCKED two-stage: Sigma estimated jointly with [b, beta] at this SNP.
# REML via RTMB -- declaring b and beta as `random` makes the Laplace integral
# over them exact (the nll is quadratic in both), so the outer objective is the
# restricted likelihood.  Point estimates and SEs are then the closed-form GLS
# quantities at the REML Sigma, the same convention lme4/glmmTMB use.
# -----------------------------------------------------------------------------
# twostage_unlocked_snp() now lives in delta_nb.R so that delta_speed.R and
# this script share one definition.


# -----------------------------------------------------------------------------
# Pairwise comparison summary for one coordinate
# -----------------------------------------------------------------------------
.cmp <- function(ea, eb, sa, sb, pa, pb, lab_a, lab_b, coord, cls) {
  ok <- is.finite(ea) & is.finite(eb) & is.finite(pa) & is.finite(pb)
  ea <- ea[ok]; eb <- eb[ok]; sa <- sa[ok]; sb <- sb[ok]
  pa <- pa[ok]; pb <- pb[ok]
  if (length(ea) < 3L) return(NULL)
  la <- -log10(pmax(pa, 1e-300)); lb <- -log10(pmax(pb, 1e-300))
  data.frame(
    class = cls, coord = coord, pair = paste(lab_a, "vs", lab_b), n = length(ea),
    r_est        = suppressWarnings(cor(ea, eb)),
    mean_abs_dif = mean(abs(ea - eb)),
    max_abs_dif  = max(abs(ea - eb)),
    rel_dif_pct  = 100 * mean(abs(ea - eb)) / mean(abs(eb)),
    SE_ratio     = mean(sa) / mean(sb),
    r_logp       = suppressWarnings(cor(la, lb)),
    rho_logp     = suppressWarnings(cor(la, lb, method = "spearman")),
    concord_05   = mean((pa < 0.05) == (pb < 0.05)),
    stringsAsFactors = FALSE)
}


# =============================================================================
# PART A : statistical equivalence
# =============================================================================
run_equivalence <- function(D = 100L, K = 2L, G = 24L, n_causal = 12L,
                            S_snps = 6L, n_cells_mean = 150L,
                            beta = c(0.30, 0.0, 0.35),
                            sigma_sd = c(0.50, 0.45, 0.50),
                            n_rep = 3L, onestage_reml = FALSE,
                            warm_start = TRUE, seed0 = 501L, verbose = TRUE) {
  raw <- list()
  for (r in seq_len(n_rep)) {
    sim <- simulate_delta_nb(D = D, K = K, G = G, n_causal = n_causal,
                             S_snps = S_snps, n_cells_mean = n_cells_mean,
                             n_cells_floor = 0L, beta = beta,
                             sigma_sd = sigma_sd, sigma_cor = 0,   # DIAGONAL
                             nZ = 0L, seed = seed0 + r)
    if (verbose) message("rep ", r, "/", n_rep, ": stage 1 ...")
    s1 <- delta_stage1(sim$donor_data, K = K, dispersion = "pooled",
                       verbose = FALSE)
    K1 <- s1$K1
    for (g in seq_len(sim$G)) {
      causal <- g <= sim$n_causal
      snp <- if (causal) sim$causal_snp else 3L
      sl  <- gene_slice(s1, g); if (length(sl$donors) < 30L) next
      Zd  <- sim$Zmat[sl$donors, , drop = FALSE]
      gv  <- sim$Gmat[sl$donors, snp]

      # --- locked two-stage (production estimator)
      nl <- tryCatch(nulllock_reml(sl$Theta, sl$V, Zd, structure = "diag"),
                     error = function(e) NULL)
      if (is.null(nl)) next
      fL <- stage2_beta_vcov(sl$Theta, build_W_list(nl$Sigma, sl$V), Zd, gv)
      if (is.null(fL)) next

      # --- unlocked two-stage
      fU <- tryCatch(twostage_unlocked_snp(sl$Theta, sl$V, Zd, gv,
                                           structure = "diag",
                                           Sigma_init = nl$Sigma),
                     error = function(e) NULL)

      # --- one-stage NB-GLMM, warm-started from Stage 1
      b0 <- if (warm_start) {
        bb <- numeric(K1 * ncol(Zd)); bb[seq_len(K1)] <- rowMeans(sl$Theta); bb
      } else NULL
      fO <- tryCatch(onestage_nb_rtmb(
        sim$donor_data, g, sim$Gmat[, snp], sim$Zmat, K,
        structure = "diag", reml = onestage_reml,
        Sigma_init = if (warm_start) nl$Sigma else NULL,
        b_init = b0,
        beta_init = if (warm_start) fL$beta else NULL,
        alpha_init = if (warm_start) median(s1$alpha[, g], na.rm = TRUE) else 0.25),
        error = function(e) NULL)

      seL <- sqrt(diag(fL$Var))
      rec <- function(arm, est, se, p, conv)
        data.frame(rep = r, gene = g, causal = causal, arm = arm,
                   coord = seq_len(K1), est = est, se = se, p = p,
                   conv = conv, stringsAsFactors = FALSE)
      raw[[length(raw) + 1L]] <-
        rec("lock", fL$beta, seL, 2 * pnorm(-abs(fL$beta / seL)), TRUE)
      if (!is.null(fU)) {
        s <- sqrt(diag(fU$Var))
        raw[[length(raw) + 1L]] <-
          rec("unlock", fU$beta, s, 2 * pnorm(-abs(fU$beta / s)), fU$conv)
      }
      if (!is.null(fO))
        raw[[length(raw) + 1L]] <-
          rec("onestage", fO$beta, fO$se, fO$p, fO$conv)
    }
  }
  raw <- do.call(rbind, raw)

  # ---- wide, then pairwise summaries ---------------------------------------
  key <- paste(raw$rep, raw$gene, raw$coord, sep = "|")
  wide <- function(arm, fld) {
    z <- raw[raw$arm == arm, ]
    setNames(z[[fld]], paste(z$rep, z$gene, z$coord, sep = "|"))
  }
  ids <- unique(key)
  grab <- function(arm, fld) unname(wide(arm, fld)[ids])
  meta <- raw[match(ids, key), c("causal", "coord")]

  summ <- list()
  for (cls in c(FALSE, TRUE)) for (k in sort(unique(meta$coord))) {
    sel <- meta$causal == cls & meta$coord == k
    clab <- paste0(if (cls) "causal" else "null", "/",
                   if (k == 1L) "main" else paste0("inter", k - 1L))
    for (pr in list(c("unlock", "onestage"), c("lock", "unlock"),
                    c("lock", "onestage"))) {
      summ[[length(summ) + 1L]] <- .cmp(
        grab(pr[1], "est")[sel], grab(pr[2], "est")[sel],
        grab(pr[1], "se")[sel],  grab(pr[2], "se")[sel],
        grab(pr[1], "p")[sel],   grab(pr[2], "p")[sel],
        pr[1], pr[2], if (k == 1L) "main" else paste0("inter", k - 1L), clab)
    }
  }
  list(raw = raw, summary = do.call(rbind, summ),
       conv = tapply(raw$conv, raw$arm, mean, na.rm = TRUE),
       truth = c(main = beta[1], beta[-1]))
}


# NOTE: the speed benchmark that used to live here has moved to delta_speed.R,
# so that equivalence and speed are measured and reported independently.
# run_speed() is kept only as a thin pointer.
run_speed <- function(...) stop("Speed benchmarking now lives in delta_speed.R")


# =============================================================================
# PART C : HETEROGENEOUS OVERDISPERSION ACROSS DONORS
#
# Counts are drawn with a donor-specific alpha_d (log-normal spread set by
# alpha_het).  The one-stage NB-GLMM has ONE alpha per gene, so donor-varying
# within-donor variance is not misspecified in it so much as ABSENT.  Giving it
# D free alpha_d is possible, but those D variance parameters are then estimated
# jointly with Sigma -- the identifiability ridge, multiplied by D.  The
# two-stage split estimates alpha_d WITHIN donor, where b_d is a constant and
# nothing competes with it.  That asymmetry is what this check measures.
#
# ARMS
#   twostage_pooled     DELTA, one alpha_g pooled across donors (current default)
#   twostage_perdonor   DELTA, alpha_dg free per donor
#   twostage_oracle     DELTA, alpha_d fixed at the TRUE value  (upper bound:
#                       separates "is there information" from "can we get it")
#   onestage_shared     full model, single alpha_g
#
# The one-stage arm uses a SHARED gene-wide dispersion because that is what the
# field does: DESeq2, edgeR, glmGamPoi, SAIGE-QTL, CASTIE and Nathan's PME all
# fit one dispersion per gene.  So the comparison is against practice, and the
# claim is that per-donor dispersion is a capability the two-stage split makes
# cheap, not that a rival parameterisation was tuned badly.  (onestage_nb_rtmb
# does accept alpha_per_donor = TRUE, but it is off by default and not an arm
# here: D free dispersion parameters estimated jointly with Sigma is not a model
# anyone fits.)
#
# REGIME WARNING.  Heteroscedastic weighting can only pay off when the
# within-donor covariance V_d is comparable to or larger than the between-donor
# Sigma; if V_d << Sigma the GLS weights are dominated by Sigma and alpha_d is
# irrelevant.  The output reports vd_over_sigma -- if it is well under ~0.5 and
# the arms tie, that is the reason, and the fix is lower base_rate or fewer
# cells per donor, not more replicates.
#
# min_cells defaults to 50 here, with n_cells_floor = 50, so no donor is near
# the sparse-donor failure mode documented in check 9 of delta_nb_sim.R.
# =============================================================================
dispersion_het_check <- function(alpha_het_grid = c(0, 1.0),
                                 D = 60L, G = 12L, n_causal = 6L, K = 2L,
                                 n_rep = 2L,
                                 n_cells_mean = 100L, n_cells_floor = 50L,
                                 min_cells = 50L,
                                 beta = c(0.30, 0.0, 0.40),
                                 sigma_sd = c(0.50, 0.50, 0.50),
                                 alpha_true = 0.3, base_rate = 0.8,
                                 run_onestage = TRUE, onestage_perdonor = FALSE,
                                 seed0 = 901L, verbose = TRUE) {
  raw <- list(); diag_rows <- list()
  arms_1s <- if (!run_onestage) character(0) else
    c("onestage_shared", if (onestage_perdonor) "onestage_perdonor")

  for (r in seq_len(n_rep)) for (het in alpha_het_grid) {
    sim <- simulate_delta_nb(
      D = D, K = K, G = G, n_causal = n_causal, S_snps = 6L,
      n_cells_mean = n_cells_mean, n_cells_floor = n_cells_floor,
      beta = beta, sigma_sd = sigma_sd, sigma_cor = 0,
      alpha_true = alpha_true, alpha_het = het, base_rate = base_rate,
      nZ = 0L, seed = seed0 + r)          # paired across het at fixed seed
    if (verbose) message("rep ", r, " / alpha_het = ", het,
                         "  (alpha_d range ",
                         paste(signif(range(sim$alpha_d), 2), collapse = "-"),
                         "): stage 1 x3 ...")

    s1 <- list(
      twostage_pooled   = delta_stage1(sim$donor_data, K = K,
                                       dispersion = "pooled",
                                       min_cells = min_cells, verbose = FALSE),
      twostage_perdonor = delta_stage1(sim$donor_data, K = K,
                                       dispersion = "per_donor",
                                       min_cells = min_cells, verbose = FALSE),
      twostage_oracle   = delta_stage1(sim$donor_data, K = K,
                                       dispersion = "fixed",
                                       alpha_fixed = matrix(sim$alpha_d, D, G),
                                       min_cells = min_cells, verbose = FALSE))

    # --- regime diagnostic: is V_d even comparable to Sigma? ---------------
    sl1 <- gene_slice(s1$twostage_pooled, 1L)
    vd  <- mean(vapply(sl1$V, function(V) mean(diag(V)), numeric(1)))
    # --- can per-donor alpha actually be recovered at this n_d? -----------
    ah  <- s1$twostage_perdonor$alpha
    acor <- suppressWarnings(cor(as.numeric(ah[, 1]), sim$alpha_d,
                                 use = "complete.obs"))
    diag_rows[[length(diag_rows) + 1L]] <- data.frame(
      rep = r, alpha_het = het,
      alpha_min = min(sim$alpha_d), alpha_max = max(sim$alpha_d),
      vd_over_sigma = vd / mean(diag(sim$Sigma_true)),
      cor_alphahat_true = acor,
      n_donor_used = sum(s1$twostage_pooled$ok[, 1]),
      n_donor_total = D)

    for (g in seq_len(sim$G)) {
      causal <- g <= sim$n_causal
      snp <- if (causal) sim$causal_snp else 3L
      add <- function(arm, est, se, p, conv, secs, nd)
        raw[[length(raw) + 1L]] <<- data.frame(
          rep = r, alpha_het = het, gene = g, causal = causal, arm = arm,
          est = est, se = se, p = p, conv = conv, secs = secs, n_donor = nd,
          stringsAsFactors = FALSE)

      for (a in names(s1)) {
        t0 <- proc.time()[["elapsed"]]
        f  <- fit_gene_snp(s1[[a]], g, snp, sim$Zmat, sim$Gmat,
                           structure = "diag", min_donors = 20L)
        tt <- proc.time()[["elapsed"]] - t0
        if (is.null(f)) next
        se <- sqrt(diag(f$Var))[3]
        add(a, f$beta[3], se, 2 * pnorm(-abs(f$beta[3] / se)), TRUE, tt,
            f$n_donor)
      }
      for (a in arms_1s) {
        t0 <- proc.time()[["elapsed"]]
        f <- tryCatch(onestage_nb_rtmb(
          sim$donor_data, g, sim$Gmat[, snp], sim$Zmat, K, structure = "diag",
          alpha_per_donor = (a == "onestage_perdonor"),
          alpha_init = alpha_true), error = function(e) NULL)
        tt <- proc.time()[["elapsed"]] - t0
        if (is.null(f)) { add(a, NA, NA, NA, FALSE, tt, NA); next }
        add(a, f$beta[3], f$se[3], f$p[3], f$conv, tt, f$n_donor)
      }
    }
  }
  raw <- do.call(rbind, raw); dg <- do.call(rbind, diag_rows)

  # ---- marginal summary ----------------------------------------------------
  arms <- unique(raw$arm)
  rows <- list()
  for (het in alpha_het_grid) for (a in arms) {
    z  <- raw[raw$alpha_het == het & raw$arm == a, ]
    zc <- z[z$causal, ]; zn <- z[!z$causal, ]
    rows[[length(rows) + 1L]] <- data.frame(
      alpha_het = het, arm = a,
      converged = mean(z$conv, na.rm = TRUE),
      bias    = mean(zc$est, na.rm = TRUE) - beta[3],
      mean_SE = mean(zc$se, na.rm = TRUE),
      emp_SD  = sd(zc$est, na.rm = TRUE),
      SE_over_SD = mean(zc$se, na.rm = TRUE) / sd(zc$est, na.rm = TRUE),
      typeI   = mean(zn$p < 0.05, na.rm = TRUE),
      power   = mean(zc$p < 0.05, na.rm = TRUE),
      secs    = mean(z$secs, na.rm = TRUE),
      n_causal = sum(is.finite(zc$est)), n_null = sum(is.finite(zn$p)),
      stringsAsFactors = FALSE)
  }

  # ---- PAIRED contrasts on identical data (the honest comparison) ----------
  wide <- reshape(raw[, c("rep", "alpha_het", "gene", "causal", "arm", "est", "se")],
                  idvar = c("rep", "alpha_het", "gene", "causal"),
                  timevar = "arm", direction = "wide")
  prs <- list(c("twostage_perdonor", "twostage_pooled"),
              c("twostage_oracle",   "twostage_perdonor"),
              if (run_onestage) c("twostage_perdonor", "onestage_shared"),
              if (run_onestage && onestage_perdonor)
                c("onestage_perdonor", "onestage_shared"))
  prs <- Filter(Negate(is.null), prs)
  prows <- list()
  for (het in alpha_het_grid) for (pr in prs) {
    ca <- paste0("est.", pr[1]); cb <- paste0("est.", pr[2])
    sa <- paste0("se.",  pr[1]); sb <- paste0("se.",  pr[2])
    if (!all(c(ca, cb, sa, sb) %in% names(wide))) next
    w <- wide[wide$alpha_het == het & wide$causal, ]
    d <- w[[ca]] - w[[cb]]; rs <- w[[sa]] / w[[sb]]
    ok <- is.finite(d) & is.finite(rs); if (sum(ok) < 3L) next
    prows[[length(prows) + 1L]] <- data.frame(
      alpha_het = het, pair = paste(pr[1], "-", pr[2]), n = sum(ok),
      mean_est_diff = mean(d[ok]), sd_est_diff = sd(d[ok]),
      mean_SE_ratio = mean(rs[ok]),
      pct_SE_change = 100 * (mean(rs[ok]) - 1),
      stringsAsFactors = FALSE)
  }
  list(raw = raw, summary = do.call(rbind, rows),
       paired = do.call(rbind, prows), regime = dg)
}


# =============================================================================
if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  do_eq <- !length(args) || "equiv" %in% args
  do_sp <- FALSE   # speed moved to delta_speed.R
  do_dh <- "disp" %in% args
  if (!requireNamespace("RTMB", quietly = TRUE)) stop("RTMB required.")

  cat("=================================================================\n")
  cat("Two-stage vs one-stage NB   (diagonal Sigma: truth AND working)\n")
  cat("=================================================================\n")

  if (do_eq) {
    cat("\n########## PART A : statistical equivalence ##########\n")
    eq <- run_equivalence()
    cat("\nTrue effects: main =", sprintf("%.2f", eq$truth[1]),
        "| interactions =", sprintf("%.2f", eq$truth[-1]), "\n")
    cat("Convergence rate by arm:\n"); print(round(eq$conv, 3))
    cat("\n--- pairwise agreement -------------------------------------------\n")
    print(eq$summary, row.names = FALSE, digits = 3)
    write.csv(eq$summary, "equivalence_summary.csv", row.names = FALSE)
    write.csv(eq$raw, "equivalence_raw.csv", row.names = FALSE)
    cat("\n  How to read it:\n")
    cat("   * `unlock vs onestage` is the ARCHITECTURE test. r_est and r_logp\n")
    cat("     near 1 with SE_ratio near 1 means the two-stage decomposition is\n")
    cat("     statistically equivalent to the full model.  Residual gaps come\n")
    cat("     from Stage 1's asymptotic V_d, so they should shrink as cells\n")
    cat("     per donor grows -- rerun at n_cells_mean = 400 to confirm.\n")
    cat("   * `lock vs unlock` is the LOCK cost. Expect SE_ratio ~ 1 on NULL\n")
    cat("     rows and SE_ratio > 1 on CAUSAL rows: the causal genotype injects\n")
    cat("     donor-varying slope variance that the null model absorbs into\n")
    cat("     Sigma.  That is deliberate conservatism, not a bug, and it is\n")
    cat("     what the unlock-refit on lead SNPs recovers.\n")
    cat("   * `lock vs onestage` is the end-to-end comparison a reader cares\n")
    cat("     about; it is the composition of the two rows above.\n")
    cat("  Saved equivalence_summary.csv, equivalence_raw.csv\n")
  }

  if (do_sp) {
    cat("\n########## PART B : speed, one gene x 1000 cis-SNPs ##########\n")
    sp <- run_speed()
    cat(sprintf("\nSetup: D = %d donors, %d cells total, one gene\n",
                sp$D, sp$n_cells))
    cat(sprintf("Two-stage fixed cost: Stage 1 %.3fs + null-lock %.3fs = %.3fs",
                sp$t_stage1, sp$t_lock, sp$t_stage1 + sp$t_lock))
    cat("  (S-independent)\n")
    cat(sprintf("One-stage per-SNP fit: median %.2fs (n = %d measured, %.0f%% converged)\n",
                sp$per_fit, length(sp$fit_times), 100 * sp$onestage_conv))
    cat("\n")
    print(sp$table, row.names = FALSE)
    write.csv(sp$table, "speed_comparison.csv", row.names = FALSE)
    i <- which(sp$table$S == 1000L)
    if (length(i)) cat(sprintf(
      "\nAt S = 1000: two-stage %.2fs vs one-stage %.0fs (~%.1f min) -> %.0fx\n",
      sp$table$twostage_total_s[i], sp$table$onestage_total_s[i],
      sp$table$onestage_total_s[i] / 60, sp$table$speedup_x[i]))
    cat("\n  Caveats to state in the paper:\n")
    cat("   * one-stage rows beyond the measured S are PROJECTED from the\n")
    cat("     median per-fit time; the column says which.\n")
    cat("   * the one-stage arm is WARM-STARTED from Stage 1, so this\n")
    cat("     understates the real gap.\n")
    cat("   * Stage 1 here covers 2 genes and is charged in full to one gene,\n")
    cat("     which also understates the gap: Stage 1 is batched over genes, so\n")
    cat("     its per-gene cost falls sharply at realistic G.\n")
    cat("   * one-stage per-fit cost grows with #cells, so at OneK1K scale\n")
    cat("     (D ~ 1000, ~500 cells/donor) both the per-fit time and the gap\n")
    cat("     widen further.\n")
    cat("  Saved speed_comparison.csv\n")
  }

  if (do_dh) {
    cat("\n########## PART C : heterogeneous overdispersion ##########\n")
    dh <- dispersion_het_check()
    cat("\n--- regime diagnostics -------------------------------------------\n")
    print(dh$regime, row.names = FALSE, digits = 3)
    cat("\n--- marginal summary (coordinate 2 interaction) -------------------\n")
    print(dh$summary, row.names = FALSE, digits = 3)
    cat("\n--- PAIRED contrasts on identical data ---------------------------\n")
    print(dh$paired, row.names = FALSE, digits = 3)
    write.csv(dh$summary, "dispersion_het_summary.csv", row.names = FALSE)
    write.csv(dh$paired,  "dispersion_het_paired.csv",  row.names = FALSE)
    write.csv(dh$raw,     "dispersion_het_raw.csv",     row.names = FALSE)
    cat("\n  How to read it:\n")
    cat("   * CHECK vd_over_sigma FIRST. Heteroscedastic weighting cannot pay\n")
    cat("     off when V_d << Sigma. Well under ~0.5 and ties everywhere means\n")
    cat("     the regime is wrong, not that the effect is absent: lower\n")
    cat("     base_rate or n_cells_mean and rerun.\n")
    cat("   * cor_alphahat_true says whether per-donor alpha is even estimable\n")
    cat("     at this n_d. If it is low, twostage_perdonor should land between\n")
    cat("     pooled and oracle, and the gap to oracle is estimation noise,\n")
    cat("     not a limit of the architecture.\n")
    cat("   * twostage_oracle is the upper bound. oracle ~ pooled at\n")
    cat("     alpha_het > 0 would mean there is no information in alpha_d to\n")
    cat("     exploit, which would retire the whole argument.\n")
    cat("   * the paired table is the claim: perdonor - pooled and\n")
    cat("     perdonor - onestage_shared, computed per gene on IDENTICAL data,\n")
    cat("     so arms are not compared through marginal means.\n")
    cat("   * onestage_shared is the field-standard comparator (one alpha per\n")
    cat("     gene, as in DESeq2 / edgeR / glmGamPoi / SAIGE-QTL / CASTIE).\n")
    cat("     perdonor - onestage_shared is therefore the headline claim: the\n")
    cat("     two-stage split can condition on donor-specific within-donor\n")
    cat("     variance, and the standard one-stage model structurally cannot.\n")
    cat("  Saved dispersion_het_{summary,paired,raw}.csv\n")
  } else cat("\n########## PART C skipped (pass `disp`) ##########\n")

  cat("\nDone.\n")
}


