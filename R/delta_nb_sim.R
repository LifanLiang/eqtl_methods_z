# =============================================================================
# DELTA-NB : simulation driver, scDesignPop adapter, self-checks
#
#   Rscript delta_nb_sim.R            # main checks (diagonal Sigma truth)
#   Rscript delta_nb_sim.R grid       # + Sigma truth x working grid (~10 min)
#   Rscript delta_nb_sim.R cells      # + low-cell-count two-stage vs one-stage
#   Rscript delta_nb_sim.R grid cells # both
#
# Ground truth is DIAGONAL by default (sigma_cor = 0), matching the default
# working structure.  The consequence of biological covariance is measured
# empirically in sigma_grid() rather than asserted.
#
# The generator draws counts from exactly the model in NB-delta.md (no
# epsilon_i, no H_d eta in Stage 1), so Stage 1 recovery is checkable.
# =============================================================================

source("~/eqtl_methods_z/R/delta_nb.R")
source("~/eqtl_methods_z/R/delta_onestage.R")   # one-stage NB-GLMM in RTMB (no glmmTMB)
suppressMessages(library(MASS))


# -----------------------------------------------------------------------------
# Generator
# -----------------------------------------------------------------------------
# beta       : length K1; beta[1] is the MAIN effect (coordinate 0)
# sigma_sd   : length K1 biological SDs -> diagonal of Sigma_true
# sigma_cor  : equicorrelation of the biological random effects.  0 = diagonal.
#              IMPORTANT: changing sigma_cor at a FIXED seed changes only the
#              realised b_d, not the genotypes / contexts / size factors, since
#              MASS::mvrnorm consumes the same number of standard normals
#              whatever Sigma is.  The grid relies on this for a paired design.
# n_low      : cell count forced on the first round(frac_low * D) donors, for
#              the heterogeneous-depth experiments.  NULL = homogeneous.
# nZ         : number of cell-level covariates; set 0 to make the two-stage and
#              the one-stage glmmTMB models exactly equivalent.
simulate_delta_nb <- function(D = 120L, K = 2L, G = 50L, n_causal = 15L,
                              S_snps = 25L, maf = 0.3,
                              n_cells_mean = 250L, n_cells_floor = 60L,
                              n_low = NULL, frac_low = 0,
                              ctx_cor = 0.5,
                              beta = c(0.30, 0.0, 0.45),
                              sigma_sd = c(0.55, 0.45, 0.50),
                              sigma_cor = 0,
                              Gamma_true = NULL,
                              alpha_true = 0.25, alpha_het = 0,
                              base_rate = 1.5,
                              lib_sd = 0.35, gpc_rho = 0.4,
                              n_gpc = 2L, nZ = 1L, seed = 2026) {
  set.seed(seed)
  K1 <- K + 1L; P <- 1L + n_gpc
  sd_k <- sigma_sd[seq_len(K1)]
  R <- matrix(sigma_cor, K1, K1); diag(R) <- 1
  Sigma_true <- outer(sd_k, sd_k) * R

  if (is.null(Gamma_true)) {
    Gamma_true <- matrix(0, K1, P)
    Gamma_true[, 1] <- c(log(base_rate), 0.40, -0.25)[seq_len(K1)]  # intercept col
    Gamma_true[1, 2] <- 0.10      # gPC1 main effect
    if (K1 >= 2) Gamma_true[2, 2] <- 0.15   # gPC1 x context 1
    if (K1 >= 3) Gamma_true[3, 2] <- 0.20   # gPC1 x context 2  <- tested coord
  }

  causal_snp <- 1L
  Gmat <- matrix(rbinom(D * S_snps, 2, maf), D, S_snps)
  g1   <- scale(Gmat[, causal_snp])[, 1]
  gpc  <- matrix(rnorm(D * n_gpc), D, n_gpc)
  gpc[, 1] <- gpc_rho * g1 + sqrt(max(1 - gpc_rho^2, 0)) * gpc[, 1]
  Hd <- cbind(1, scale(gpc))

  # Per-donor overdispersion.  The D normals are ALWAYS drawn, so alpha_het = 0
  # and alpha_het > 0 stay paired at a fixed seed (same stream consumed).
  alpha_d <- alpha_true * exp(rnorm(D, 0, 1) * alpha_het - alpha_het^2 / 2)

  n_lowD <- if (is.null(n_low)) 0L else as.integer(round(frac_low * D))
  is_low <- seq_len(D) <= n_lowD

  Delta_true <- array(0, dim = c(K1, D, G))
  donor_data <- vector("list", D)
  bet <- beta[seq_len(K1)]

  for (d in seq_len(D)) {
    n   <- if (is_low[d]) n_low else rpois(1, n_cells_mean) + n_cells_floor
    ctx <- MASS::mvrnorm(n, rep(0, K),
                         matrix(ctx_cor, K, K) + diag(1 - ctx_cor, K))
    X <- cbind(1, ctx)
    if (nZ > 0L) {
      Z  <- matrix(rnorm(n * nZ), n, nZ); xi <- rep(0.12, nZ)
      zc <- as.numeric(Z %*% xi)
    } else { Z <- NULL; zc <- rep(0, n) }
    s <- exp(rnorm(n, 0, lib_sd)); s <- s / exp(mean(log(s)))
    bD <- MASS::mvrnorm(G, rep(0, K1), Sigma_true)      # G x K1
    if (K1 == 1L) bD <- matrix(bD, ncol = 1L)
    if (G  == 1L) bD <- matrix(bD, nrow = 1L)           # G = 1 degenerates too

    Y  <- matrix(0L, G, n)
    HG <- as.numeric(Gamma_true %*% Hd[d, ])
    for (g in seq_len(G)) {
      gt  <- if (g <= n_causal) Gmat[d, causal_snp] else 0
      Del <- gt * bet + HG + bD[g, ]
      Delta_true[, d, g] <- Del
      mu  <- exp(pmin(log(s) + as.numeric(X %*% Del) + zc, 700))
      Y[g, ] <- rnbinom(n, mu = mu, size = 1 / alpha_d[d])
    }
    donor_data[[d]] <- list(Y = Y, X = X, Z = Z, s = s)
  }

  list(donor_data = donor_data, Gmat = Gmat, Hd = Hd, Zmat = Hd,
       K = K, K1 = K1, G = G, D = D, n_causal = n_causal, is_low = is_low,
       causal_snp = causal_snp, beta = bet, Gamma_true = Gamma_true,
       Sigma_true = Sigma_true, sigma_cor = sigma_cor,
       alpha_true = alpha_true, alpha_d = alpha_d, alpha_het = alpha_het,
       Delta_true = Delta_true, nZ = nZ)
}


# -----------------------------------------------------------------------------
# scDesignPop adapter
# -----------------------------------------------------------------------------
# Size factors MUST be computed globally across donors.  Computing them within
# donor removes exactly the between-donor baseline variation that beta_0 and
# Sigma_00 are meant to measure.
build_donor_data <- function(counts, cell_df, ctx_cols, cov_cols = NULL,
                             size_factors = NULL, center_contexts = TRUE) {
  stopifnot(ncol(counts) == nrow(cell_df), all(ctx_cols %in% names(cell_df)))
  if (is.null(size_factors)) {
    ls <- colSums(counts)
    size_factors <- ls / exp(mean(log(pmax(ls, 1))))
  }
  Xall <- as.matrix(cell_df[, ctx_cols, drop = FALSE])
  if (center_contexts) Xall <- scale(Xall)          # global, NOT per donor
  donors <- as.character(cell_df$donor); ud <- unique(donors)
  lapply(ud, function(dd) {
    idx <- which(donors == dd)
    list(Y = as.matrix(counts[, idx, drop = FALSE]),
         X = cbind(1, Xall[idx, , drop = FALSE]),
         Z = if (is.null(cov_cols)) NULL
             else as.matrix(cell_df[idx, cov_cols, drop = FALSE]),
         s = size_factors[idx], donor = dd)
  })
}

align_donors <- function(donor_data, geno, Hd) {
  ids <- vapply(donor_data, function(z) z$donor, character(1))
  stopifnot(all(ids %in% rownames(geno)), all(ids %in% rownames(Hd)))
  list(donor_data = donor_data, Gmat = geno[ids, , drop = FALSE],
       Zmat = Hd[ids, , drop = FALSE])
}


# -----------------------------------------------------------------------------
# shared Stage 2 helper: one gene, one SNP, a given donor subset
# -----------------------------------------------------------------------------
fit_gene_snp <- function(s1, g, snp, Zmat, Gmat, structure = "diag",
                         donor_subset = NULL, min_donors = 20L) {
  sl <- gene_slice(s1, g)
  dsel <- seq_along(sl$donors)
  if (!is.null(donor_subset)) dsel <- which(sl$donors %in% donor_subset)
  if (length(dsel) < min_donors) return(NULL)
  Th <- sl$Theta[, dsel, drop = FALSE]
  Vl <- sl$V[dsel]
  dn <- sl$donors[dsel]
  Zd <- Zmat[dn, , drop = FALSE]
  nl <- tryCatch(nulllock_reml(Th, Vl, Zd, structure = structure),
                 error = function(e) NULL)
  if (is.null(nl)) return(NULL)
  Wl  <- build_W_list(nl$Sigma, Vl)
  fit <- stage2_beta_vcov(Th, Wl, Zd, Gmat[dn, snp])
  if (is.null(fit)) return(NULL)
  c(fit, list(Sigma = nl$Sigma, n_donor = length(dn)))
}


# =============================================================================
# Sigma truth x working grid
#
# Fixes relative to the first version:
#   * PAIRED seeds: the same seed is used for every truth correlation, so the
#     genotypes, donors, contexts and size factors are identical across arms
#     and only the realised b_d differs.
#   * REPLICATED over n_rep independent genotype/donor draws, so Type I columns
#     are not one realisation of the design.
#   * beta_2 lowered so power is NOT saturated at 1.00.
#   * sigma_sd made genuinely anisotropic, which is the setting where a scalar
#     working Sigma should break per-coordinate calibration.
#   * contrSE_over_SD added, separating "corrects an overstated variance" from
#     "genuinely more efficient".
# =============================================================================
sigma_grid <- function(cors = c(0, 0.6),
                       structures = c("scalar", "diag", "unstructured"),
                       n_rep = 5L, D = 100L, G = 30L, n_causal = 15L, K = 2L,
                       n_cells_mean = 180L,
                       beta = c(0.30, 0.0, 0.18),
                       sigma_sd = c(0.20, 0.90, 0.40),
                       seed0 = 11L, verbose = TRUE) {
  acc <- list()
  for (rho in cors) for (st in structures)
    acc[[paste(rho, st)]] <- list(pc = NULL, pj = numeric(0),
                                  pk = numeric(0), b2 = numeric(0),
                                  se2 = numeric(0), ce = numeric(0),
                                  cse = numeric(0))
  for (r in seq_len(n_rep)) {
    for (rho in cors) {
      # same seed across rho => paired design (see simulate_delta_nb notes)
      sim <- simulate_delta_nb(D = D, K = K, G = G, n_causal = n_causal,
                               S_snps = 12L, n_cells_mean = n_cells_mean,
                               beta = beta, sigma_sd = sigma_sd,
                               sigma_cor = rho, seed = seed0 + r)
      if (verbose) message("rep ", r, " / truth cor ", rho, ": stage 1 ...")
      s1 <- delta_stage1(sim$donor_data, K = K, dispersion = "pooled",
                         verbose = FALSE)
      for (st in structures) {
        key <- paste(rho, st); A <- acc[[key]]
        for (g in seq_len(sim$G)) {
          snp <- if (g <= sim$n_causal) sim$causal_snp else 4L
          fit <- fit_gene_snp(s1, g, snp, sim$Zmat, sim$Gmat,
                              structure = st, min_donors = 30L)
          if (is.null(fit)) next
          sek <- sqrt(diag(fit$Var)); zk <- fit$beta / sek
          ct  <- stage2_contrast(fit, 2L, 3L)
          chi <- tryCatch(
            as.numeric(t(fit$beta) %*% solve(fit$Var) %*% fit$beta),
            error = function(e) NA_real_)
          if (g > sim$n_causal) {
            A$pc <- rbind(A$pc, 2 * pnorm(-abs(zk)))   # ALL coordinates
            A$pj <- c(A$pj, pchisq(chi, df = sim$K1, lower.tail = FALSE))
            A$pk <- c(A$pk, unname(ct["p"]))
          } else {
            A$b2  <- c(A$b2, fit$beta[3]); A$se2 <- c(A$se2, sek[3])
            A$ce  <- c(A$ce, unname(ct["est"])); A$cse <- c(A$cse, unname(ct["se"]))
          }
        }
        acc[[key]] <- A
      }
    }
  }

  truth_contr <- beta[2] - beta[3]
  rows <- list()
  for (rho in cors) for (st in structures) {
    A <- acc[[paste(rho, st)]]
    ci <- colMeans(A$pc < 0.05, na.rm = TRUE)
    names(ci) <- paste0("coordI_", seq_along(ci))
    rows[[length(rows) + 1L]] <- data.frame(
      truth_cor = rho, working = st,
      npar   = sigma_spec(st, length(sigma_sd))$npar,
      as.list(ci),
      jointI = mean(A$pj < 0.05, na.rm = TRUE),
      contrI = mean(A$pk < 0.05, na.rm = TRUE),
      bias_b2 = mean(A$b2, na.rm = TRUE) - beta[3],
      SE_over_SD = mean(A$se2, na.rm = TRUE) / sd(A$b2, na.rm = TRUE),
      power  = mean(2 * pnorm(-abs(A$b2 / A$se2)) < 0.05, na.rm = TRUE),
      contr_SE = mean(A$cse, na.rm = TRUE),
      contr_SD = sd(A$ce, na.rm = TRUE),
      contrSE_over_SD = mean(A$cse, na.rm = TRUE) / sd(A$ce, na.rm = TRUE),
      bias_contr = mean(A$ce, na.rm = TRUE) - truth_contr,
      n_null = nrow(A$pc), n_causal = length(A$b2))
  }
  do.call(rbind, rows)
}


# =============================================================================
# LOW CELL COUNT: two-stage vs one-stage NB-GLMM
#
# A fraction frac_low of donors is forced to n_low cells; the rest get n_high.
# Three arms, all testing the same coordinate on the same data:
#
#   two_stage_all   every donor, heteroscedasticity handled explicitly by V_d
#   two_stage_high  LOW-COUNT DONORS DROPPED -- the question is whether the
#                   V_d weighting actually earns its keep relative to simply
#                   filtering.  If two_stage_all is anti-conservative relative
#                   to two_stage_high, the low-count tail is poisoning
#                   calibration and the paper should recommend a min-cell
#                   filter rather than claim robustness.
#   one_stage       NB-GLMM with diagonal random slopes fitted in RTMB by
#                   Laplace (delta_onestage.R) -- the full model DELTA is an
#                   approximation to, sharing AD engine and optimizer so the
#                   comparison is architecture, not software.  Reports convergence
#                   rate as well as bias/calibration: a one-stage model that
#                   fails to converge on sparse donors is a real cost even if
#                   it is more efficient when it does converge.
#
# alpha is estimated JOINTLY with Sigma in the one-stage arm -- that is the
# identifiability ridge the two-stage split avoids, so watch `converged`.
#
# nZ is set to 0 so the two models are exactly equivalent in their fixed and
# random structure, leaving cell depth as the only difference between arms.
# =============================================================================

.cell_df <- function(sim) {
  parts <- lapply(seq_len(sim$D), function(d) {
    dd <- sim$donor_data[[d]]
    data.frame(donor = d,
               X1 = dd$X[, 2], X2 = dd$X[, 3],
               logs = log(dd$s),
               gpc1 = sim$Hd[d, 2], gpc2 = sim$Hd[d, 3])
  })
  df <- do.call(rbind, parts); df$donor <- factor(df$donor); df
}

# One-stage arm now uses onestage_nb_rtmb() from delta_onestage.R.
# .cell_df() is retained only for debugging / optional glmmTMB cross-checks.

cellcount_check <- function(n_low_grid = c(8L, 15L, 40L), frac_low = 0.3,
                            n_high = 150L, D = 80L, G = 16L, n_causal = 8L,
                            n_rep = 3L, K = 2L,
                            beta = c(0.30, 0.0, 0.35),
                            sigma_sd = c(0.50, 0.50, 0.50),
                            run_onestage = TRUE, onestage_reml = FALSE,
                            seed0 = 301L, verbose = TRUE) {
  have_tmb <- run_onestage && requireNamespace("RTMB", quietly = TRUE)
  arms <- c("two_stage_all", "two_stage_high", if (have_tmb) "one_stage")
  acc <- list()
  for (nl in n_low_grid) for (a in arms)
    acc[[paste(nl, a)]] <- list(b = numeric(0), se = numeric(0),
                                p0 = numeric(0), p1 = numeric(0),
                                nd = numeric(0), conv = logical(0),
                                secs = numeric(0))

  for (r in seq_len(n_rep)) for (nl in n_low_grid) {
    sim <- simulate_delta_nb(D = D, K = K, G = G, n_causal = n_causal,
                             S_snps = 8L, n_cells_mean = n_high,
                             n_cells_floor = 0L, n_low = nl, frac_low = frac_low,
                             beta = beta, sigma_sd = sigma_sd, sigma_cor = 0,
                             nZ = 0L, seed = seed0 + r)
    high <- which(!sim$is_low)
    if (verbose) message("rep ", r, " / n_low = ", nl, " (",
                         sum(sim$is_low), " low donors): stage 1 ...")
    t_s1 <- system.time(
      s1 <- delta_stage1(sim$donor_data, K = K, dispersion = "pooled",
                         verbose = FALSE))[["elapsed"]]

    for (g in seq_len(sim$G)) {
      snp <- if (g <= sim$n_causal) sim$causal_snp else 3L
      # ---- two-stage, all donors
      t0 <- proc.time()[["elapsed"]]
      f1 <- fit_gene_snp(s1, g, snp, sim$Zmat, sim$Gmat, min_donors = 20L)
      t1 <- proc.time()[["elapsed"]] - t0
      # ---- two-stage, high-count donors only
      t0 <- proc.time()[["elapsed"]]
      f2 <- fit_gene_snp(s1, g, snp, sim$Zmat, sim$Gmat,
                         donor_subset = high, min_donors = 20L)
      t2 <- proc.time()[["elapsed"]] - t0
      # ---- one-stage glmmTMB
      f3 <- NULL; t3 <- NA_real_
      if (have_tmb) {
        t0 <- proc.time()[["elapsed"]]
        f3 <- tryCatch(onestage_fit_coord(
          sim$donor_data, g, sim$Gmat[, snp], sim$Zmat, K,
          coord = 3L, structure = "diag", reml = onestage_reml),
          error = function(e) NULL)
        t3 <- proc.time()[["elapsed"]] - t0
      }

      put <- function(key, est, se, p, nd, conv, secs) {
        A <- acc[[key]]
        if (g > sim$n_causal) A$p0 <- c(A$p0, p) else {
          A$b <- c(A$b, est); A$se <- c(A$se, se); A$p1 <- c(A$p1, p)
        }
        A$nd <- c(A$nd, nd); A$conv <- c(A$conv, conv); A$secs <- c(A$secs, secs)
        acc[[key]] <<- A
      }
      if (!is.null(f1)) {
        s <- sqrt(diag(f1$Var))[3]
        put(paste(nl, "two_stage_all"), f1$beta[3], s,
            2 * pnorm(-abs(f1$beta[3] / s)), f1$n_donor, TRUE, t1 + t_s1 / sim$G)
      }
      if (!is.null(f2)) {
        s <- sqrt(diag(f2$Var))[3]
        put(paste(nl, "two_stage_high"), f2$beta[3], s,
            2 * pnorm(-abs(f2$beta[3] / s)), f2$n_donor, TRUE, t2 + t_s1 / sim$G)
      }
      if (have_tmb) {
        if (is.null(f3)) {
          A <- acc[[paste(nl, "one_stage")]]
          A$conv <- c(A$conv, FALSE); A$secs <- c(A$secs, t3)
          acc[[paste(nl, "one_stage")]] <- A
        } else {
          put(paste(nl, "one_stage"), f3$est, f3$se, f3$p, sim$D, f3$conv, t3)
        }
      }
    }
  }

  rows <- list()
  for (nl in n_low_grid) for (a in arms) {
    A <- acc[[paste(nl, a)]]
    rows[[length(rows) + 1L]] <- data.frame(
      n_low = nl, arm = a,
      n_donor = mean(A$nd, na.rm = TRUE),
      converged = mean(A$conv, na.rm = TRUE),
      bias = mean(A$b, na.rm = TRUE) - beta[3],
      mean_SE = mean(A$se, na.rm = TRUE),
      emp_SD = sd(A$b, na.rm = TRUE),
      SE_over_SD = mean(A$se, na.rm = TRUE) / sd(A$b, na.rm = TRUE),
      typeI = mean(A$p0 < 0.05, na.rm = TRUE),
      power = mean(A$p1 < 0.05, na.rm = TRUE),
      secs_per_gene = mean(A$secs, na.rm = TRUE),
      n_fit = length(A$b), n_null = length(A$p0))
  }
  do.call(rbind, rows)
}


# =============================================================================
# MAIN CHECKS (diagonal Sigma truth, diagonal working Sigma)
# =============================================================================
if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  cat("=============================================================\n")
  cat("DELTA-NB self-checks   (Sigma truth = DIAGONAL, working = diag)\n")
  cat("=============================================================\n")
  if (!requireNamespace("RTMB", quietly = TRUE))
    stop("RTMB is required. install.packages('RTMB')")

  sim <- simulate_delta_nb(sigma_cor = 0, seed = 7)
  cs  <- sim$causal_snp

  ## ---- 1. Stage 1 -----------------------------------------------------------
  cat("\n[1] Stage 1 (dispersion = pooled)\n")
  t1 <- system.time(
    s1 <- delta_stage1(sim$donor_data, K = sim$K, dispersion = "pooled",
                       verbose = FALSE))
  cat(sprintf("    %.1fs | backend %s | usable donor-gene fits %.1f%%\n",
              t1[["elapsed"]], s1$backend, 100 * mean(s1$ok)))
  cat(sprintf("    alpha: true %.3f | pooled median %.3f\n",
              sim$alpha_true, median(s1$alpha, na.rm = TRUE)))
  err <- s1$Theta - sim$Delta_true
  cat(sprintf("    Delta recovery: bias %+.4f | RMSE %.4f\n",
              mean(err, na.rm = TRUE), sqrt(mean(err^2, na.rm = TRUE))))
  zs <- unlist(lapply(seq_len(s1$G), function(g) {
    k <- which(s1$ok[, g]); if (!length(k)) return(numeric(0))
    sd_ <- vapply(k, function(d) sqrt(s1$V[[d]][2, 2, g]), numeric(1))
    (s1$Theta[2, k, g] - sim$Delta_true[2, k, g]) / sd_
  }))
  cat(sprintf("    z = (Delta_hat - Delta)/sqrt(V): sd %.3f (target 1.00) | 95%% cov %.3f\n",
              sd(zs, na.rm = TRUE), mean(abs(zs) < 1.96, na.rm = TRUE)))
  cat("    (base_rate = 0.3, n_cells_mean = 60 to find where this breaks -- E3)\n")

  ## ---- 2. Null-lock, averaged over null genes -------------------------------
  # One gene cannot separate bias from noise: SD of a variance estimate is
  # about sqrt(2/D)*sigma^2.  Average over the null genes instead.
  cat("\n[2] Null-lock REML, structure = diag, averaged over null genes\n")
  Sg <- array(NA_real_, dim = c(sim$K1, (sim$G - sim$n_causal)))
  jj <- 0L
  for (g in (sim$n_causal + 1L):sim$G) {
    sl <- gene_slice(s1, g); if (length(sl$donors) < 30L) next
    nl <- tryCatch(nulllock_reml(sl$Theta, sl$V,
                                 sim$Zmat[sl$donors, , drop = FALSE],
                                 structure = "diag"), error = function(e) NULL)
    if (is.null(nl)) next
    jj <- jj + 1L; Sg[, jj] <- diag(nl$Sigma)
  }
  Sg <- Sg[, seq_len(jj), drop = FALSE]
  cat("    true Sigma diag :", sprintf("%.3f", diag(sim$Sigma_true)), "\n")
  cat("    REML mean       :", sprintf("%.3f", rowMeans(Sg)), "\n")
  cat("    REML SD         :", sprintf("%.3f", apply(Sg, 1, sd)), "\n")
  cat(sprintf("    (n = %d null genes; expected SD ~ sqrt(2/D)*sigma^2 = %s)\n",
              jj, paste(sprintf("%.3f", sqrt(2 / s1$D) * diag(sim$Sigma_true)),
                        collapse = " ")))

  ## ---- 3. screen == per-SNP joint GLS ---------------------------------------
  cat("\n[3] Algebraic equivalence: Schur screen vs per-SNP joint GLS\n")
  sl  <- gene_slice(s1, sim$n_causal + 1L)
  Zd  <- sim$Zmat[sl$donors, , drop = FALSE]
  nl1 <- nulllock_reml(sl$Theta, sl$V, Zd, structure = "diag")
  Wl  <- build_W_list(nl1$Sigma, sl$V)
  Gd  <- sim$Gmat[sl$donors, , drop = FALSE]
  scr <- stage2_screen(sl$Theta, Wl, Zd, Gd)
  mb <- mv <- 0
  for (s in seq_len(ncol(Gd))) {
    mf <- stage2_beta_vcov(sl$Theta, Wl, Zd, Gd[, s])
    mb <- max(mb, max(abs(mf$beta - scr$beta[, s])))
    mv <- max(mv, max(abs(sqrt(diag(mf$Var)) - scr$se[, s])))
  }
  cat(sprintf("    max |beta diff| = %.2e | max |se diff| = %.2e\n", mb, mv))
  stopifnot(mb < 1e-8, mv < 1e-8); cat("    OK\n")

  ## ---- 4. Schur vs naive SE --------------------------------------------------
  cat("\n[4] Cost of dropping the Schur cross-term\n")
  Wf <- t(vapply(Wl, as.vector, numeric(s1$K1^2)))
  naive <- sqrt(diag(solve(matrix(crossprod(Gd[, cs]^2, Wf), s1$K1, s1$K1))))
  cat(sprintf("    coord 2: Schur %.4f | naive %.4f | ratio %.2f\n",
              scr$se[2, cs], naive[2], naive[2] / scr$se[2, cs]))

  ## ---- 5. nuisance block, tested on a CONFOUNDED coordinate ------------------
  # Gamma_true[3, 2] = 0.20 puts a gPC1 x context-2 interaction on exactly the
  # coordinate tested below; with gpc_rho = 0.4 the expected omitted-variable
  # bias is about 0.20 * gpc_rho / sd(G).
  cat("\n[5] Omitting the gPC-by-context nuisance block (confounded coord)\n")
  sdG <- sd(sim$Gmat[, cs])
  cat(sprintf("    gPC1 x context2 effect = %.2f | sd(G) = %.3f | predicted bias ~ %+.3f\n",
              sim$Gamma_true[3, 2], sdG, sim$Gamma_true[3, 2] * 0.4 / sdG))
  bf <- bi <- numeric(0)
  for (g in seq_len(sim$n_causal)) {
    ff <- fit_gene_snp(s1, g, cs, sim$Zmat, sim$Gmat, min_donors = 30L)
    sg <- gene_slice(s1, g); if (length(sg$donors) < 30L) next
    Zi <- sim$Zmat[sg$donors, 1, drop = FALSE]
    ni <- tryCatch(nulllock_reml(sg$Theta, sg$V, Zi, structure = "diag"),
                   error = function(e) NULL)
    if (is.null(ff) || is.null(ni)) next
    fi <- stage2_beta_vcov(sg$Theta, build_W_list(ni$Sigma, sg$V), Zi,
                           sim$Gmat[sg$donors, cs])
    bf <- c(bf, ff$beta[3]); bi <- c(bi, fi$beta[3])
  }
  cat(sprintf("    true beta_2 = %.3f\n", sim$beta[3]))
  cat(sprintf("    full nuisance  : mean %.3f (bias %+.3f)\n",
              mean(bf), mean(bf) - sim$beta[3]))
  cat(sprintf("    intercept only : mean %.3f (bias %+.3f)\n",
              mean(bi), mean(bi) - sim$beta[3]))

  ## ---- 6. null calibration (smoke test only) ---------------------------------
  cat("\n[6] Null calibration -- SMOKE TEST (one genotype draw, few genes)\n")
  pv <- numeric(0)
  for (g in (sim$n_causal + 1L):sim$G) {
    f <- fit_gene_snp(s1, g, 5L, sim$Zmat, sim$Gmat, min_donors = 30L)
    if (is.null(f)) next
    s <- sqrt(diag(f$Var))[3]
    pv <- c(pv, 2 * pnorm(-abs(f$beta[3] / s)))
  }
  cat(sprintf("    n=%d | mean p %.3f | FPR@0.05 %.3f | KS p %.3f\n",
              length(pv), mean(pv), mean(pv < 0.05),
              suppressWarnings(ks.test(pv, "punif")$p.value)))
  cat("    NOT a calibration result: all genes share one genotype draw.\n")
  cat("    Use the replicated grid (arg `grid`) for Type I.\n")

  ## ---- 7. power --------------------------------------------------------------
  cat("\n[7] Causal genes at the causal SNP\n")
  pc <- numeric(0)
  for (g in seq_len(sim$n_causal)) {
    f <- fit_gene_snp(s1, g, cs, sim$Zmat, sim$Gmat, min_donors = 30L)
    if (is.null(f)) next
    s <- sqrt(diag(f$Var))[3]
    pc <- c(pc, 2 * pnorm(-abs(f$beta[3] / s)))
  }
  cat(sprintf("    median p(beta_2) = %.2e | power@0.05 = %.2f\n",
              median(pc), mean(pc < 0.05)))

  ## ---- 8. Sigma grid ---------------------------------------------------------
  if ("grid" %in% args) {
    cat("\n[8] Sigma truth x working grid (paired seeds, replicated; ~10 min)\n")
    tab <- sigma_grid()
    print(tab, row.names = FALSE, digits = 3)
    write.csv(tab, "sigma_grid.csv", row.names = FALSE)
    cat("\n  How to read it:\n")
    cat("   * coordI should sit near 0.05 in every cell -> per-coordinate tests\n")
    cat("     survive a diagonal working Sigma even under correlated truth.\n")
    cat("   * coordI_k is reported PER COORDINATE.  sigma_sd = 0.20/0.90/0.40\n")
    cat("     gives variances 0.04/0.81/0.16, mean 0.337, so a scalar phi is\n")
    cat("     too LARGE for coords 1 and 3 (conservative) and too SMALL for\n")
    cat("     coord 2 (anti-conservative).  That bidirectional failure is the\n")
    cat("     argument for diagonal over scalar and needs both columns to see.\n")
    cat("   * contrSE_over_SD > 1 under diag at truth_cor > 0 is CONSERVATISM:\n")
    cat("     omitting positive Cov(b_j,b_k) inflates Var(b_j - b_k).\n")
    cat("   * contr_SE: unstructured vs diag at truth_cor > 0 is the efficiency\n")
    cat("     the off-diagonals actually buy for contrast tests.\n")
    cat("   * at truth_cor = 0, unstructured should cost a little power vs diag\n")
    cat("     for the extra parameters, with no calibration benefit.\n")
    cat("  Saved sigma_grid.csv\n")
  } else cat("\n[8] skipped (pass `grid`).\n")

  ## ---- 9. low cell count ------------------------------------------------------
  if ("cells" %in% args) {
    cat("\n[9] Low cell count: two-stage vs one-stage glmmTMB (slow)\n")
    tab2 <- cellcount_check()
    print(tab2, row.names = FALSE, digits = 3)
    write.csv(tab2, "cellcount_grid.csv", row.names = FALSE)
    cat("\n  How to read it:\n")
    cat("   * two_stage_all vs two_stage_high: does V_d weighting beat simply\n")
    cat("     dropping the low-count donors?  Compare power at equal SE_over_SD.\n")
    cat("     If SE_over_SD for two_stage_all falls below ~1 as n_low shrinks,\n")
    cat("     the Stage 1 normal approximation is failing on the sparse tail\n")
    cat("     and a min-cell filter is the honest recommendation.\n")
    cat("   * one_stage `converged`: a full model that fails on sparse donors\n")
    cat("     is a real cost even where it is more efficient when it works.\n")
    cat("   * secs_per_gene is per SNP for one_stage and amortised Stage 1 plus\n")
    cat("     one screen for the two-stage arms -- the gap widens with #SNPs.\n")
    cat("  Saved cellcount_grid.csv\n")
  } else cat("\n[9] skipped (pass `cells`; needs glmmTMB).\n")

  cat("\nDone.\n")
}
