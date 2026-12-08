# =============================================================================
# DELTA : three-arm head-to-head  (speed AND statistical equivalence)
#
#   Rscript delta_speed.R              # default grid
#   Rscript delta_speed.R quick        # small grid, run this first
#
# THREE ARMS, ALL COLD START, IDENTICAL DATA
#
#   (1) onestage   One NB-GLMM refit per SNP (RTMB Laplace), cold start each.
#   (2) unlock     Two-stage.  Stage 1 once per gene, then Sigma re-estimated
#                  jointly with [b, beta] by REML at EVERY SNP.
#   (3) lock       Two-stage.  Stage 1 once per gene, Sigma estimated ONCE
#                  under beta = 0, then the closed-form GEMM screen.
#
# THE DECOMPOSITION.  Arms 2 and 3 share an identical Stage 1, so each
# comparison isolates exactly one design choice:
#
#   1 vs 2   THE TWO-STAGE DESIGN, on its own.  Both arms refit per SNP; the
#            difference is a cell-level Laplace GLMM over N cells versus a
#            donor-level Gaussian REML over D summary statistics.  No lock
#            involved, so this is the cost of the architecture alone -- and the
#            price it pays is Stage 1's asymptotic V_d, nothing else.
#
#   2 vs 3   THE NULL-LOCK, on its own.  Identical Stage 1, identical estimand,
#            identical Gaussian second stage.  The only difference is whether
#            Sigma is re-estimated per SNP (no reuse possible, so iterative) or
#            locked once (reusable, so the whole cis-window collapses to three
#            GEMMs).  This is the extra speed-up unique to DELTA, and the small
#            power price is the SE inflation on signal-carrying coordinates.
#
#   1 vs 3   End to end, the composition of the two above.
#
# BOTH AXES VARIED:  S (cis-window size) and cells per donor.
#
# The SAME fits feed both outputs, so speed and equivalence are never from
# different runs.  Arms 1 and 2 are per-SNP: n_eval fits are MEASURED and larger
# S is projected (labelled).  Arm 3's screen is timed directly at every S.
#
# Requires: RTMB.
# =============================================================================

source("~/eqtl_methods_z/R/delta_nb_sim.R")     # generator; pulls delta_nb.R + delta_onestage.R

# NOTE: `expr` must be re-evaluated on each repeat.  Passing it as a promise and
# referencing it in a loop times the FIRST force only -- R caches the promise, so
# later repeats return instantly and the median collapses to 0.
.med_time <- function(expr, reps = 25L) {
  e <- substitute(expr); pf <- parent.frame()
  median(vapply(seq_len(reps),
                function(i) system.time(eval(e, pf))[["elapsed"]], numeric(1)))
}

.env_header <- function() {
  si <- sessionInfo()
  cat(sprintf("R %s.%s | %s\n", R.version$major, R.version$minor, si$platform))
  cat(sprintf("BLAS: %s | OMP_NUM_THREADS: %s | RTMB %s\n\n",
              if (is.null(si$BLAS)) "unknown" else basename(si$BLAS),
              { t <- Sys.getenv("OMP_NUM_THREADS", ""); if (nzchar(t)) t else "unset" },
              tryCatch(as.character(utils::packageVersion("RTMB")),
                       error = function(e) "?")))
}

.cmp <- function(z, ca, cb, lab, cells, coord, snpcls = NA_character_) {
  ea <- z[[paste0(ca, "_est")]]; eb <- z[[paste0(cb, "_est")]]
  sa <- z[[paste0(ca, "_se")]];  sb <- z[[paste0(cb, "_se")]]
  pa <- z[[paste0(ca, "_p")]];   pb <- z[[paste0(cb, "_p")]]
  ok <- is.finite(ea) & is.finite(eb) & is.finite(pa) & is.finite(pb)
  if (sum(ok) < 3L) return(NULL)
  ea <- ea[ok]; eb <- eb[ok]; sa <- sa[ok]; sb <- sb[ok]; pa <- pa[ok]; pb <- pb[ok]
  la <- -log10(pmax(pa, 1e-300)); lb <- -log10(pmax(pb, 1e-300))
  data.frame(cells = cells, snp = snpcls, coord = coord, pair = lab,
             n = length(ea),
             r_est = suppressWarnings(cor(ea, eb)),
             mean_abs_dif = mean(abs(ea - eb)),
             max_abs_dif  = max(abs(ea - eb)),
             rel_dif_pct  = 100 * mean(abs(ea - eb)) / mean(abs(eb)),
             SE_ratio = mean(sa) / mean(sb),
             r_logp = suppressWarnings(cor(la, lb)),
             concord_05 = mean((pa < 0.05) == (pb < 0.05)),
             stringsAsFactors = FALSE)
}


# =============================================================================
run_benchmark <- function(cells_grid = c(50L, 150L, 400L),
                          S_grid = c(1L, 10L, 100L, 1000L),
                          D = 100L, K = 2L, G = 6L, n_eval = 4L,
                          beta = c(0.30, 0.0, 0.35),
                          sigma_sd = c(0.50, 0.45, 0.50),
                          screen_reps = 25L, seed = 777L, verbose = TRUE) {
  S_max <- max(S_grid); K1 <- K + 1L
  speed <- list(); raw <- list(); notes <- list()

  for (cells in cells_grid) {
    if (verbose) message("=== cells/donor = ", cells, " ===")
    sim <- simulate_delta_nb(D = D, K = K, G = G, n_causal = G,
                             S_snps = S_max, n_cells_mean = cells,
                             n_cells_floor = 0L, beta = beta,
                             sigma_sd = sigma_sd, sigma_cor = 0, nZ = 0L,
                             seed = seed)
    n_cells <- sum(vapply(sim$donor_data, function(z) ncol(z$Y), numeric(1)))

    # ---- Stage 1, shared by arms 2 and 3 -----------------------------------
    # Charged from a SINGLE-GENE fit: no credit for batching across genes.
    dd1 <- lapply(sim$donor_data, function(z)
      list(Y = z$Y[1L, , drop = FALSE], X = z$X, Z = z$Z, s = z$s))
    t_s1 <- system.time(delta_stage1(dd1, K = K, dispersion = "pooled",
                                     verbose = FALSE))[["elapsed"]]
    t_s1_batch <- system.time(
      s1 <- delta_stage1(sim$donor_data, K = K, dispersion = "pooled",
                         verbose = FALSE))[["elapsed"]]

    # ---- arm 3 fixed cost + screen at every S ------------------------------
    sl <- gene_slice(s1, 1L); Zd <- sim$Zmat[sl$donors, , drop = FALSE]
    t_lock <- .med_time(nulllock_reml(sl$Theta, sl$V, Zd, structure = "diag"), 5L)
    nl <- nulllock_reml(sl$Theta, sl$V, Zd, structure = "diag")
    Wl <- build_W_list(nl$Sigma, sl$V)
    Gd <- sim$Gmat[sl$donors, , drop = FALSE]
    t_screen <- vapply(S_grid, function(S)
      .med_time(stage2_screen(sl$Theta, Wl, Zd, Gd[, seq_len(S), drop = FALSE]),
                screen_reps), numeric(1))

    # ---- arms 1 and 2: n_eval real per-SNP fits, both cold -----------------
    if (verbose) message("  per-SNP fits: ", G * n_eval, " one-stage + ",
                         G * n_eval, " unlocked ...")
    t_os <- numeric(0); t_un <- numeric(0); nconv_os <- 0L; nconv_un <- 0L
    for (g in seq_len(G)) {
      slg <- gene_slice(s1, g); if (length(slg$donors) < 30L) next
      Zg  <- sim$Zmat[slg$donors, , drop = FALSE]
      nlg <- tryCatch(nulllock_reml(slg$Theta, slg$V, Zg, structure = "diag"),
                      error = function(e) NULL)
      if (is.null(nlg)) next
      scr <- stage2_screen(slg$Theta, build_W_list(nlg$Sigma, slg$V), Zg,
                           sim$Gmat[slg$donors, seq_len(n_eval), drop = FALSE])
      for (s in seq_len(n_eval)) {
        gv <- sim$Gmat[slg$donors, s]
        # (1) one-stage, cold
        tt <- system.time(fo <- tryCatch(onestage_nb_rtmb(
          sim$donor_data, g, sim$Gmat[, s], sim$Zmat, K, structure = "diag"),
          error = function(e) NULL))[["elapsed"]]
        t_os <- c(t_os, tt)
        # (2) two-stage unlocked, cold (no Sigma_init -> cold REML start)
        tu <- system.time(fu <- tryCatch(twostage_unlocked_snp(
          slg$Theta, slg$V, Zg, gv, structure = "diag"),
          error = function(e) NULL))[["elapsed"]]
        t_un <- c(t_un, tu)
        if (!is.null(fo) && isTRUE(fo$conv)) nconv_os <- nconv_os + 1L
        if (!is.null(fu) && isTRUE(fu$conv)) nconv_un <- nconv_un + 1L
        if (is.null(fo) || is.null(fu) || !isTRUE(fo$conv)) next
        su <- sqrt(diag(fu$Var))
        raw[[length(raw) + 1L]] <- data.frame(
          cells = cells, gene = g, snp = s,
          causal = (s == sim$causal_snp), coord = seq_len(K1),
          onestage_est = fo$beta, onestage_se = fo$se, onestage_p = fo$p,
          unlock_est = fu$beta, unlock_se = su,
          unlock_p = 2 * pnorm(-abs(fu$beta / su)),
          lock_est = scr$beta[, s], lock_se = scr$se[, s],
          lock_p = scr$pval_context[, s], stringsAsFactors = FALSE)
      }
    }
    per_os <- if (length(t_os)) median(t_os) else NA_real_
    per_un <- if (length(t_un)) median(t_un) else NA_real_

    tot_os <- per_os * S_grid
    tot_un <- t_s1 + per_un * S_grid
    tot_lk <- t_s1 + t_lock + t_screen
    speed[[length(speed) + 1L]] <- data.frame(
      cells = cells, n_cells = n_cells, S = S_grid,
      os_perSNP_s  = round(per_os, 3),  os_total_s = round(tot_os, 2),
      un_stage1_s  = round(t_s1, 3),
      un_perSNP_s  = round(per_un, 4),  un_total_s = round(tot_un, 3),
      lk_lock_s    = round(t_lock, 3),
      lk_screen_s  = round(t_screen, 5), lk_total_s = round(tot_lk, 3),
      x_design     = round(tot_os / tot_un, 1),   # arm 1 / arm 2
      x_lock       = round(tot_un / tot_lk, 1),   # arm 2 / arm 3
      x_total      = round(tot_os / tot_lk, 1),   # arm 1 / arm 3
      src = ifelse(S_grid <= n_eval, "measured", "arms 1-2 projected"),
      stringsAsFactors = FALSE)
    notes[[length(notes) + 1L]] <- data.frame(
      cells = cells, n_cells = n_cells,
      stage1_single_gene_s = round(t_s1, 3),
      stage1_batch_s = round(t_s1_batch, 3), batch_genes = G,
      stage1_per_gene_batched_s = round(t_s1_batch / G, 4),
      fits_each = length(t_os),
      conv_onestage = nconv_os, conv_unlock = nconv_un)
  }

  raw <- do.call(rbind, raw)
  # Split by causal vs null SNP: the lock only absorbs variance where the
  # genotype actually injects donor-varying slope variance, so pooling causal
  # and null SNPs dilutes and understates the lock cost.
  eq <- list()
  if (!is.null(raw)) for (cl in unique(raw$cells))
    for (cz in c(TRUE, FALSE)) for (k in sort(unique(raw$coord))) {
      z <- raw[raw$cells == cl & raw$causal == cz & raw$coord == k, ]
      if (!nrow(z)) next
      cn <- if (k == 1L) "main" else paste0("inter", k - 1L)
      sc <- if (cz) "causal" else "null"
      eq[[length(eq) + 1L]] <- .cmp(z, "onestage", "unlock",
                                    "1 vs 2  design", cl, cn, sc)
      eq[[length(eq) + 1L]] <- .cmp(z, "lock", "unlock",
                                    "3 vs 2  lock",   cl, cn, sc)
      eq[[length(eq) + 1L]] <- .cmp(z, "lock", "onestage",
                                    "3 vs 1  total",  cl, cn, sc)
    }
  list(speed = do.call(rbind, speed),
       equiv = do.call(rbind, Filter(Negate(is.null), eq)),
       equiv_raw = raw, notes = do.call(rbind, notes),
       D = D, K = K, truth = beta)
}


# =============================================================================
if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (!requireNamespace("RTMB", quietly = TRUE)) stop("RTMB required.")
  cat("=================================================================\n")
  cat("DELTA : one-stage vs two-stage-per-SNP vs two-stage-locked\n")
  cat("        identical data, all cold start\n")
  cat("=================================================================\n")
  .env_header()

  b <- if ("quick" %in% args)
    run_benchmark(cells_grid = c(50L, 150L), S_grid = c(1L, 10L, 100L),
                  G = 3L, n_eval = 2L)
  else run_benchmark()

  cat(sprintf("D = %d donors, K = %d contexts, diagonal Sigma (truth = working)\n",
              b$D, b$K))
  cat(sprintf("True effects: main %.2f | interactions %s\n\n",
              b$truth[1], paste(sprintf("%.2f", b$truth[-1]), collapse = " ")))

  cat("--- Stage 1 accounting (speed table charges the single-gene figure) ---\n")
  print(b$notes, row.names = FALSE)

  cat("\n--- SPEED --------------------------------------------------------\n")
  cat("  x_design = arm1/arm2 (two-stage design) | x_lock = arm2/arm3 (lock+GEMM)\n")
  cat("  x_total  = arm1/arm3                    | arms 2,3 share Stage 1\n\n")
  print(b$speed, row.names = FALSE)
  write.csv(b$speed, "headtohead_speed.csv", row.names = FALSE)

  cat("\n--- STATISTICAL EQUIVALENCE (same fits) --------------------------\n")
  print(b$equiv, row.names = FALSE, digits = 3)
  write.csv(b$equiv, "headtohead_equivalence.csv", row.names = FALSE)
  write.csv(b$equiv_raw, "headtohead_equivalence_raw.csv", row.names = FALSE)

  cat("\n  Reading the two tables as one argument:\n")
  cat("   * `1 vs 2  design` is the price of the two-stage decomposition with\n")
  cat("     no lock involved. r_est ~ 1 and small rel_dif_pct means the\n")
  cat("     architecture is near-lossless. SE_ratio is SE(arm1)/SE(arm2), so\n")
  cat("     < 1 means the TWO-STAGE SE is the larger one. A gap that does NOT\n")
  cat("     shrink with cells is likely REML (arm 2) vs ML (arm 1) on the\n")
  cat("     variance components rather than an architecture cost -- re-run the\n")
  cat("     one-stage arm with reml = TRUE to separate them.\n")
  cat("   * `3 vs 2  lock` is the price of locking Sigma. Expect SE_ratio ~ 1\n")
  cat("     on the zero-effect coordinate and > 1 where there is true signal:\n")
  cat("     the causal genotype injects slope variance the null model absorbs\n")
  cat("     into Sigma. That is the 'small price for power'.\n")
  cat("   * x_design RISES with S and asymptotes to the per-SNP cost ratio,\n")
  cat("     because arm 2 carries Stage 1 as a fixed cost that dominates at\n")
  cat("     small S. For the architecture claim compare os_perSNP_s against\n")
  cat("     un_perSNP_s directly: the latter should be FLAT in cells/donor\n")
  cat("     while the former grows roughly linearly with it.\n")
  cat("   * x_lock should GROW with S (arm 2 pays per SNP, arm 3 pays once)\n")
  cat("     and be roughly flat in cells/donor (both share Stage 1).\n")
  cat("     Those two orthogonal patterns are the claim.\n")
  cat("   * src = projected means the measured per-SNP median was multiplied\n")
  cat("     by S for arms 1 and 2; arm 3's screen is timed directly at every S.\n")
  cat("  Saved headtohead_{speed,equivalence,equivalence_raw}.csv\n")

  cat("\nDone.\n")
}
