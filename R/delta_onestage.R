# =============================================================================
# One-stage NB mixed model -- the "full model" DELTA approximates.
#
#   y_i ~ NB(mu_i, alpha)
#   log mu_i = log s_i + sum_k X_ik * Delta_{d(i),k}
#   Delta_d  = B z_d + G_d beta + b_d ,   b_d ~ MVN(0, Sigma)
#
# Implemented in RTMB so the comparison against the two-stage estimator shares
# an AD engine, a Laplace approximation and an optimizer -- any difference is
# then architecture, not glmmTMB internals.  Also removes the TMB/Matrix ABI
# headache on recent R.
#
# alpha is a single gene-wide overdispersion, estimated JOINTLY with Sigma.
# That joint estimation is the identifiability ridge the two-stage split is
# designed to avoid, so this function is also the vehicle for experiment E1:
# profile opt$par over (log_alpha, log Sigma_kk) and look at the contours.
#
# Requires: RTMB.  Source delta_nb.R first (uses sigma_spec).
# =============================================================================

# donor_data : as for delta_stage1 (Y = G x n_d, X = n_d x K1, s, Z ignored)
# g          : gene index
# Gvec       : length-D genotype dosages for the SNP under test
# Zmat       : D x q nuisance design, column 1 = intercept
# reml       : TRUE puts the fixed effects in the random block so the Laplace
#              integral over them yields the restricted likelihood (matching
#              the two-stage null-lock convention).  FALSE = ML, matching
#              glmmTMB's default.
onestage_nb_rtmb <- function(donor_data, g, Gvec, Zmat, K,
                             structure = "diag", rank = 2L, reml = FALSE,
                             alpha_per_donor = FALSE,
                             alpha_init = 0.25, Sigma_init = NULL,
                             b_init = NULL, beta_init = NULL,
                             silent = TRUE) {
  if (!requireNamespace("RTMB", quietly = TRUE)) stop("RTMB required.")
  D <- length(donor_data); K1 <- K + 1L; q <- ncol(Zmat)
  stopifnot(length(Gvec) == D, nrow(Zmat) == D)

  yl <- lapply(donor_data, function(dd) as.numeric(dd$Y[g, ]))
  Xl <- lapply(donor_data, function(dd) as.matrix(dd$X[, seq_len(K1), drop = FALSE]))
  ol <- lapply(donor_data, function(dd) log(dd$s))
  keep_d <- which(vapply(yl, function(y) length(y) > 0 && sum(y) > 0, logical(1)))
  if (length(keep_d) < 10L) return(NULL)

  spec <- sigma_spec(structure, K1, rank)
  if (is.null(Sigma_init)) Sigma_init <- diag(0.25, K1)

  # crude starting values: pooled log-rate for the intercept coordinate
  b0 <- numeric(K1 * q)
  tot <- sum(unlist(yl[keep_d])); nc <- length(unlist(yl[keep_d]))
  b0[1] <- log(max(tot / nc, 1e-3))

  # nA = 1 for a single gene-wide alpha, D for free per-donor alphas.
  nA <- if (alpha_per_donor) D else 1L
  dat <- list(y = yl, X = Xl, off = ol, Gv = Gvec, Z = Zmat,
              keep = keep_d, K1 = K1, q = q, nA = nA,
              diagRE = if (structure %in% c("diag", "scalar")) 1 else 0)
  if (!is.null(b_init))    b0 <- b_init
  par <- list(beta = if (is.null(beta_init)) numeric(K1) else beta_init,
              bnuis = b0,
              log_alpha = rep(log(alpha_init), nA),
              bmat = matrix(0, K1, D),
              Spar = spec$init(Sigma_init))

  nll <- function(p) {
    RTMB::getAll(p, dat)
    Sigma <- spec$unpack(Spar)
    zero <- rep(0, K1)
    f <- 0
    # For diagonal / scalar Sigma the random-effect density is a product of
    # univariate normals, so hoist the log-determinant out of the donor loop and
    # skip D calls to dmvnorm.  Only scalar indexing of Sigma is used, which is
    # AD-safe for every parameterisation.
    if (diagRE > 0) {
      hld <- 0.5 * K1 * log(2 * pi)
      for (k in seq_len(K1)) hld <- hld + 0.5 * log(Sigma[k, k])
    }
    for (d in keep) {
      # one shared alpha, or D free per-donor alphas (D extra parameters,
      # estimated jointly with Sigma -- that is the point of the comparison)
      th <- 1 / exp(log_alpha[if (nA > 1) d else 1L])
      bd <- bmat[, d]
      if (diagRE > 0) {
        qf <- 0
        for (k in seq_len(K1)) qf <- qf + bd[k] * bd[k] / Sigma[k, k]
        f <- f + hld + 0.5 * qf
      } else {
        f <- f - RTMB::dmvnorm(bd, mu = zero, Sigma = Sigma, log = TRUE)
      }
      # Delta_d = B z_d + G_d beta + b_d,  with b = vec(B) column-major
      Del <- bd + Gv[d] * beta
      for (j in seq_len(q))
        Del <- Del + Z[d, j] * bnuis[((j - 1L) * K1 + 1L):(j * K1)]
      eta <- off[[d]] + X[[d]] %*% Del
      mu  <- exp(eta)
      yy  <- y[[d]]
      # NB2 log-likelihood, written out so only lgamma/log are needed
      f <- f - sum(lgamma(yy + th) - lgamma(th) - lgamma(yy + 1) +
                   th * (log(th) - log(th + mu)) +
                   yy * (log(mu) - log(th + mu)))
    }
    f
  }

  rand <- if (reml) c("bmat", "beta", "bnuis") else "bmat"
  obj <- RTMB::MakeADFun(nll, par, random = rand, silent = silent)
  opt <- tryCatch(nlminb(obj$par, obj$fn, obj$gr,
                         control = list(iter.max = 400, eval.max = 600)),
                  error = function(e) NULL)
  if (is.null(opt)) return(NULL)

  sdr <- tryCatch(RTMB::sdreport(obj), error = function(e) NULL)
  if (is.null(sdr)) return(NULL)
  est <- as.list(sdr, "Estimate"); sde <- as.list(sdr, "Std. Error")
  bhat <- as.numeric(est$beta); bse <- as.numeric(sde$beta)
  pdH <- isTRUE(sdr$pdHess)
  Sg  <- as.matrix(spec$unpack(
    if (reml) opt$par[grepl("^Spar", names(opt$par))] else est$Spar))

  list(beta = bhat, se = bse,
       p = 2 * pnorm(-abs(bhat / pmax(bse, 1e-12))),
       alpha = exp(as.numeric(est$log_alpha)),
       alpha_per_donor = alpha_per_donor,
       Sigma = Sg, n_donor = length(keep_d),
       conv = isTRUE(opt$convergence == 0) && pdH && all(is.finite(bse)),
       nll = opt$objective, opt = opt, sdr = sdr)
}

# Convenience wrapper matching the arm interface used in cellcount_check().
onestage_fit_coord <- function(donor_data, g, Gvec, Zmat, K, coord = 3L, ...) {
  f <- onestage_nb_rtmb(donor_data, g, Gvec, Zmat, K, ...)
  if (is.null(f)) return(NULL)
  list(est = f$beta[coord], se = f$se[coord], p = f$p[coord],
       conv = f$conv, alpha = f$alpha, n_donor = f$n_donor)
}
