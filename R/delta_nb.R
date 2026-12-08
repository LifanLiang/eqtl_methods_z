# =============================================================================
# DELTA : Differential Expression Linked To Alleles
#         Two-stage Negative-Binomial dynamic eQTL mapping -- reference impl.
#
#   Stage 1   : per-donor NB GLM  ->  Delta_hat_d  (K1 = K+1 coords) and V_dg
#   Null-lock : per-gene REML for Sigma (RTMB), structure pluggable
#   Stage 2   : Schur-complement cis screen for beta, nuisance B profiled out
#               per SNP (= Frisch-Waugh in the W-metric)
#
# MODEL (per gene)
#   Stage 1, within donor d, cells i:
#       y_i ~ NB(mu_i, alpha)
#       log mu_i = log s_i + sum_{k=0..K} X_ik Delta_dk + Z_i xi_d
#       (no cell-level epsilon: the NB dispersion IS the cell-level noise)
#       (no H_d eta: collinear with X_i0 = 1, absorbed into Delta_d0)
#       omega_i = mu_i / (1 + alpha mu_i)                        IRLS weight
#       V_d     = [ (Xtil' diag(omega) Xtil)^{-1} ]_{1:K1, 1:K1}   SUB-BLOCK
#
#   Stage 2, across donors:
#       Delta_hat_d ~ MVN( B z_d + G_d beta , Sigma + V_d )
#       z_d = [1, C_d]'  (q-vector), B is K1 x q, vec(B) = b
#
# SIGMA STRUCTURE (default "diag").
#   "diag"         K1 params.  Gives every coordinate its own biological
#                  variance -- precisely what a scalar phi*I cannot do, and the
#                  documented failure mode of scalar working covariances.
#   "scalar"       1 param.  Kept only as the CellRegMap-style comparator.
#   "lowrank"      K1*r - r(r-1)/2 + K1 params.  Sigma = Lambda Lambda' + Psi,
#                  Lambda lower-trapezoidal for rotational identifiability.
#   "unstructured" K1(K1+1)/2 params via log-Cholesky.
#
#   NOTE: diagonal Sigma does NOT make W_d = (Sigma + V_d)^{-1} diagonal, since
#   V_d carries the sampling correlation between context coordinates.  Stage 2
#   therefore still couples coordinates; what is dropped is only the BIOLOGICAL
#   cross-coordinate covariance.  Expect per-coordinate tests to be robust to
#   this and the joint / contrast tests not to be -- measured by the sigma grid
#   in delta_nb_sim.R.  stage2_beta_vcov(robust = TRUE) gives a sandwich SE
#   that stays valid under a misspecified working Sigma.
#
# DEPENDENCIES
#   required : RTMB  (the null-lock is REML only)
#   optional : glmGamPoi (preferred Stage 1 backend; batched IRLS otherwise)
#
# MEMORY.  Under NB the IRLS weight is gene-specific, so V is indexed by
# (donor, gene) and no longer factorises as sigma2_dg * Cshape_d.  At K1=7,
# D=982, G=15000 the dense tensor is ~5.8 GB: run genes in chunks.
# =============================================================================


# -----------------------------------------------------------------------------
# small helpers
# -----------------------------------------------------------------------------

psd_project <- function(S, eps = 1e-8) {
  S <- (S + t(S)) / 2
  e <- eigen(S, symmetric = TRUE)
  e$vectors %*% diag(pmax(e$values, eps), nrow(S)) %*% t(e$vectors)
}

psd_n_clamped <- function(S, eps = 1e-8) {
  S <- (S + t(S)) / 2
  sum(eigen(S, symmetric = TRUE, only.values = TRUE)$values < eps)
}

.safe_solve <- function(A) tryCatch(chol2inv(chol(A)), error = function(e) {
  tryCatch(solve(A), error = function(e2) NULL)
})

# cells x p -> cells x p^2, row i = vec(xtil_i xtil_i'); column (j-1)*p + i
# holds x_i x_j, matching column-major vec().
.row_outer <- function(Xtil) {
  p <- ncol(Xtil)
  Xtil[, rep(seq_len(p), times = p), drop = FALSE] *
  Xtil[, rep(seq_len(p), each  = p), drop = FALSE]
}

.zero_mat <- function(nr, nc, par) {
  M <- matrix(0, nr, nc)
  if (inherits(par, "advector")) M <- RTMB::AD(M)
  M
}


# =============================================================================
# SIGMA PARAMETERISATIONS
# A spec is list(name, npar, init(Sigma0) -> par, unpack(par) -> Sigma).
# unpack must be AD-safe (plain numerics AND RTMB advectors).
# =============================================================================

sigma_spec <- function(structure = c("diag", "scalar", "lowrank",
                                     "unstructured", "intercept"),
                       K1, rank = 2L) {
  structure <- match.arg(structure)

  # "intercept": a donor random INTERCEPT only -- context slopes are forced to
  # zero biological variance.  The Nathan-et-al-PME / random-intercept analogue:
  # it models repeated sampling of cells from a donor but denies that donors
  # differ in their CONTEXT RESPONSE.  Coordinate 1 is the intercept.
  if (structure == "intercept") {
    return(list(
      name = "intercept", npar = 1L, rank = NA_integer_,
      init = function(S0) log(max(S0[1, 1], 1e-6)),
      unpack = function(par) {
        S <- .zero_mat(K1, K1, par)
        S[1, 1] <- exp(par[1])
        S
      }))
  }

  if (structure == "diag") {
    return(list(
      name = "diag", npar = as.integer(K1), rank = NA_integer_,
      init = function(S0) log(pmax(diag(S0), 1e-6)),
      unpack = function(par) {
        S <- .zero_mat(K1, K1, par)
        for (k in seq_len(K1)) S[k, k] <- exp(par[k])
        S
      }))
  }

  if (structure == "scalar") {
    return(list(
      name = "scalar", npar = 1L, rank = NA_integer_,
      init = function(S0) log(max(mean(diag(S0)), 1e-6)),
      unpack = function(par) {
        S <- .zero_mat(K1, K1, par)
        for (k in seq_len(K1)) S[k, k] <- exp(par[1])
        S
      }))
  }

  if (structure == "lowrank") {
    r  <- as.integer(rank)
    nl <- as.integer(K1 * r - r * (r - 1L) / 2L)   # lower-trapezoidal Lambda
    return(list(
      name = paste0("lowrank(r=", r, ")"), npar = nl + as.integer(K1), rank = r,
      init = function(S0) {
        e  <- eigen((S0 + t(S0)) / 2, symmetric = TRUE)
        Lm <- e$vectors[, seq_len(r), drop = FALSE] %*%
              diag(sqrt(pmax(e$values[seq_len(r)], 1e-6)), r)
        for (j in seq_len(r)) if (j > 1) Lm[seq_len(j - 1), j] <- 0
        v <- numeric(0)
        for (j in seq_len(r)) v <- c(v, Lm[j:K1, j])
        c(v, log(pmax(diag(S0) - rowSums(Lm^2), 1e-4)))
      },
      unpack = function(par) {
        L <- .zero_mat(K1, r, par); idx <- 1L
        for (j in seq_len(r)) for (i in j:K1) { L[i, j] <- par[idx]; idx <- idx + 1L }
        S <- L %*% t(L)
        for (k in seq_len(K1)) S[k, k] <- S[k, k] + exp(par[nl + k])
        S
      }))
  }

  # unstructured: log-Cholesky
  list(
    name = "unstructured", npar = as.integer(K1 * (K1 + 1) / 2), rank = NA_integer_,
    init = function(S0) {
      L <- t(chol(psd_project(S0))); out <- numeric(K1 * (K1 + 1) / 2); idx <- 1L
      for (j in seq_len(K1)) for (i in j:K1) {
        out[idx] <- if (i == j) log(L[i, j]) else L[i, j]; idx <- idx + 1L }
      out
    },
    unpack = function(par) {
      L <- .zero_mat(K1, K1, par); idx <- 1L
      for (j in seq_len(K1)) for (i in j:K1) {
        L[i, j] <- if (i == j) exp(par[idx]) else par[idx]; idx <- idx + 1L }
      L %*% t(L)
    })
}


# =============================================================================
# STAGE 1 : per-donor Negative-Binomial extraction
# =============================================================================

# Batched NB IRLS at FIXED per-gene alpha; also the prototype for the GEMM
# acceleration (one Gram GEMM per IRLS iteration for ALL genes at once).
nb_irls_batch <- function(Y, Xtil, offset, alpha, maxit = 50L, tol = 1e-8,
                          Beta_init = NULL) {
  G <- nrow(Y); p <- ncol(Xtil)
  XX <- .row_outer(Xtil)
  if (is.null(Beta_init)) {
    L0   <- log(pmax(Y, 0.5)) - rep(offset, each = G)
    Beta <- t(qr.solve(Xtil, t(L0)))
  } else Beta <- Beta_init
  Eta <- Beta %*% t(Xtil) + rep(offset, each = G)
  it <- 0L
  for (it in seq_len(maxit)) {
    Mu   <- exp(pmin(Eta, 700))
    Wt   <- Mu / (1 + alpha * Mu)
    Zwrk <- (Eta - rep(offset, each = G)) + (Y - Mu) / Mu
    Gfl  <- Wt %*% XX
    Rhs  <- (Wt * Zwrk) %*% Xtil
    Bnew <- Beta
    for (g in seq_len(G)) {
      Gi <- .safe_solve(matrix(Gfl[g, ], p, p))
      if (!is.null(Gi)) Bnew[g, ] <- as.numeric(Gi %*% Rhs[g, ])
    }
    delta <- max(abs(Bnew - Beta), na.rm = TRUE)
    Beta  <- Bnew
    Eta   <- Beta %*% t(Xtil) + rep(offset, each = G)
    if (is.finite(delta) && delta < tol) break
  }
  list(Beta = Beta, Mu = exp(pmin(Eta, 700)), iter = it)
}

# Cox-Reid adjusted profile estimate of alpha (within-donor: debits p, not D*p).
nb_alpha_cr <- function(Y, Xtil, offset, alpha_init = 0.1,
                        lo = 1e-4, hi = 50, maxit = 3L) {
  G <- nrow(Y); p <- ncol(Xtil); XX <- .row_outer(Xtil)
  alpha <- rep(alpha_init, G)
  for (outer in seq_len(maxit)) {
    Mu <- nb_irls_batch(Y, Xtil, offset, alpha)$Mu
    for (g in seq_len(G)) {
      mu <- Mu[g, ]; y <- Y[g, ]
      negl <- function(la) {
        a <- exp(la); th <- 1 / a
        ll <- sum(lgamma(y + th) - lgamma(th) - lgamma(y + 1) +
                  th * log(th / (th + mu)) + y * log(mu / (th + mu)))
        Gr <- matrix(as.numeric((mu / (1 + a * mu)) %*% XX), p, p)
        ld <- tryCatch(determinant(Gr, logarithm = TRUE)$modulus,
                       error = function(e) 0)
        -(ll - 0.5 * as.numeric(ld))
      }
      alpha[g] <- exp(tryCatch(optimize(negl, c(log(lo), log(hi)))$minimum,
                               error = function(e) log(alpha[g])))
    }
  }
  alpha
}

# alpha_fixed (dispersion = "fixed") may be:
#   length 1       one alpha for every gene and donor
#   length G       per gene, shared across donors
#   D x G matrix   per donor AND gene  (row d used for donor d)
# Build matrix(alpha_d, D, G) for a per-donor oracle.
.alpha_for_donor <- function(a, d, G) {
  if (is.null(a)) return(NULL)
  if (is.matrix(a)) return(as.numeric(a[d, ]))
  if (length(a) == 1L) return(rep(as.numeric(a), G))
  if (length(a) == G) return(as.numeric(a))
  stop("alpha_fixed must be length 1, length G, or a D x G matrix.")
}

# donor_data[[d]] = list(Y = G x n_d counts, X = n_d x K1 (col 1 = ones),
#                        Z = n_d x nZ or NULL, s = length n_d size factors)
delta_stage1 <- function(donor_data, K,
                         dispersion = c("pooled", "per_donor", "fixed"),
                         alpha_fixed = NULL,
                         backend = c("auto", "glmGamPoi", "irls"),
                         shrinkage = TRUE, min_cells = 20L, min_counts = 5L,
                         verbose = TRUE) {
  dispersion <- match.arg(dispersion); backend <- match.arg(backend)
  if (backend == "auto")
    backend <- if (requireNamespace("glmGamPoi", quietly = TRUE)) "glmGamPoi" else "irls"

  D <- length(donor_data); K1 <- K + 1L; G <- nrow(donor_data[[1]]$Y)
  Theta <- array(NA_real_, dim = c(K1, D, G))
  Vlist <- vector("list", D)
  alpha <- matrix(NA_real_, D, G)
  ok    <- matrix(FALSE, D, G)

  design_d <- function(dd) {
    Xtil <- if (is.null(dd$Z)) dd$X else cbind(dd$X, dd$Z)
    stopifnot(ncol(Xtil) >= K1,
              isTRUE(all.equal(unname(dd$X[, 1]), rep(1, nrow(dd$X)))))
    Xtil
  }

  fit_one <- function(d, alpha_use) {
    dd <- donor_data[[d]]; Xtil <- design_d(dd); off <- log(dd$s)
    if (nrow(Xtil) < min_cells) return(NULL)
    if (backend == "glmGamPoi") {
      f <- glmGamPoi::glm_gp(
        as.matrix(dd$Y), design = Xtil, size_factors = FALSE, offset = off,
        overdispersion = if (is.null(alpha_use)) TRUE else alpha_use,
        overdispersion_shrinkage = if (is.null(alpha_use)) shrinkage else FALSE,
        do_cox_reid_adjustment = TRUE, verbose = FALSE)
      list(Beta = f$Beta, Mu = f$Mu, alpha = f$overdispersions,
           Xtil = Xtil, p = ncol(Xtil))
    } else {
      a <- if (is.null(alpha_use)) nb_alpha_cr(dd$Y, Xtil, off) else alpha_use
      f <- nb_irls_batch(dd$Y, Xtil, off, a)
      list(Beta = f$Beta, Mu = f$Mu, alpha = a, Xtil = Xtil, p = ncol(Xtil))
    }
  }

  a0 <- if (dispersion == "fixed") alpha_fixed else NULL
  pass <- vector("list", D)
  for (d in seq_len(D)) {
    if (verbose && d %% 50 == 0) message("  stage1 pass1: donor ", d, "/", D)
    pass[[d]] <- fit_one(d, .alpha_for_donor(a0, d, G))
    if (!is.null(pass[[d]])) alpha[d, ] <- pass[[d]]$alpha
  }

  if (dispersion == "pooled") {
    ap <- exp(apply(log(pmax(alpha, 1e-6)), 2, median, na.rm = TRUE))
    ap[!is.finite(ap)] <- 0.1
    if (verbose) message("  pooled alpha median ", signif(median(ap), 3))
    for (d in seq_len(D)) {
      if (verbose && d %% 50 == 0) message("  stage1 pass2: donor ", d, "/", D)
      pass[[d]] <- fit_one(d, ap)
      if (!is.null(pass[[d]])) alpha[d, ] <- ap
    }
  }

  for (d in seq_len(D)) {
    f <- pass[[d]]; Varr <- array(NA_real_, dim = c(K1, K1, G))
    if (is.null(f)) { Vlist[[d]] <- Varr; next }
    p   <- f$p
    Gfl <- (f$Mu / (1 + f$alpha * f$Mu)) %*% .row_outer(f$Xtil)   # G x p^2
    tot <- rowSums(donor_data[[d]]$Y)
    for (g in seq_len(G)) {
      if (tot[g] < min_counts) next
      Gi <- .safe_solve(matrix(Gfl[g, ], p, p)); if (is.null(Gi)) next
      Vg <- Gi[seq_len(K1), seq_len(K1), drop = FALSE]
      if (any(!is.finite(Vg)) || min(diag(Vg)) <= 0) next
      Theta[, d, g] <- f$Beta[g, seq_len(K1)]
      Varr[, , g]   <- (Vg + t(Vg)) / 2
      ok[d, g]      <- TRUE
    }
    Vlist[[d]] <- Varr
  }

  list(Theta = Theta, V = Vlist, alpha = alpha, ok = ok,
       K1 = K1, D = D, G = G, dispersion = dispersion, backend = backend)
}

gene_slice <- function(s1, g) {
  keep <- which(s1$ok[, g])
  list(Theta  = matrix(s1$Theta[, keep, g], nrow = s1$K1),
       V      = lapply(keep, function(d) s1$V[[d]][, , g]),
       donors = keep)
}


# =============================================================================
# NULL-LOCK : REML for Sigma under beta = 0
#   Delta_hat_d ~ MVN(X_d b, Sigma + V_d),  X_d = (z_d' kron I_K1)[, keep]
# Declaring b as `random` makes the Laplace integral EXACT (the nll is
# quadratic in b), so the outer objective is the RESTRICTED likelihood and the
# log|A_b| penalty is supplied automatically.
# =============================================================================

.Xd_list <- function(Zmat, K1, keep) {
  lapply(seq_len(nrow(Zmat)), function(d)
    t(kronecker(matrix(Zmat[d, ], ncol = 1), diag(K1))[keep, , drop = FALSE]))
}

# Internal only: cheap FGLS/MoM pass used as the REML starting value.  Carries
# the X_d A_b^{-1} X_d' correction so the start is not systematically low.
# Never returned as the estimate.
.mom_warmstart <- function(Theta_g, V_list, XD, nb, iters = 30L) {
  K1 <- nrow(Theta_g); D <- ncol(Theta_g)
  Sigma <- psd_project(diag(K1)); b <- numeric(nb)
  for (it in seq_len(iters)) {
    Wl <- lapply(V_list, function(Vd) .safe_solve(Sigma + Vd))
    if (any(vapply(Wl, is.null, logical(1)))) break
    Ab <- matrix(0, nb, nb); tb <- numeric(nb)
    for (d in seq_len(D)) {
      XtW <- crossprod(XD[[d]], Wl[[d]])
      Ab  <- Ab + XtW %*% XD[[d]]; tb <- tb + as.numeric(XtW %*% Theta_g[, d])
    }
    Abi <- .safe_solve(Ab); if (is.null(Abi)) break
    b <- as.numeric(Abi %*% tb)
    S <- matrix(0, K1, K1)
    for (d in seq_len(D)) {
      e <- Theta_g[, d] - as.numeric(XD[[d]] %*% b)
      S <- S + tcrossprod(e) - V_list[[d]] + XD[[d]] %*% Abi %*% t(XD[[d]])
    }
    Sigma <- psd_project(S / D)
  }
  list(Sigma = Sigma, b = b)
}

# structure : "diag" (default), "scalar", "lowrank", "unstructured"
nulllock_reml <- function(Theta_g, V_list, Zmat, keep = NULL,
                          structure = "diag", rank = 2L,
                          Sigma_init = NULL, b_init = NULL) {
  if (!requireNamespace("RTMB", quietly = TRUE))
    stop("RTMB is required for the null-lock. install.packages('RTMB')")
  K1 <- nrow(Theta_g); D <- ncol(Theta_g); q <- ncol(Zmat)
  if (is.null(keep)) keep <- rep(TRUE, q * K1)
  nb <- sum(keep)
  XD <- .Xd_list(Zmat, K1, keep)

  spec <- sigma_spec(structure, K1, rank)
  if (is.null(Sigma_init) || is.null(b_init)) {
    ws <- .mom_warmstart(Theta_g, V_list, XD, nb)
    if (is.null(Sigma_init)) Sigma_init <- ws$Sigma
    if (is.null(b_init))     b_init     <- ws$b
  }

  dat <- list(Theta = Theta_g, V = V_list, XD = XD, K1 = K1, D = D)
  par <- list(b = b_init, Spar = spec$init(Sigma_init))

  nll <- function(p) {
    RTMB::getAll(p, dat)
    Sigma <- spec$unpack(Spar)
    f <- 0
    for (d in seq_len(D)) {
      mu <- XD[[d]] %*% b
      f  <- f - RTMB::dmvnorm(Theta[, d], mu = mu,
                              Sigma = Sigma + V[[d]], log = TRUE)
    }
    f
  }
  obj <- RTMB::MakeADFun(nll, par, random = "b", silent = TRUE)
  opt <- nlminb(obj$par, obj$fn, obj$gr)
  Sg  <- spec$unpack(opt$par[grepl("^Spar", names(opt$par))])
  list(Sigma = as.matrix(Sg), b = as.numeric(obj$env$parList()$b),
       keep = keep, structure = spec$name, npar = spec$npar,
       conv = opt$convergence, nll = opt$objective, opt = opt)
}

# -----------------------------------------------------------------------------
# NULL-LOCK VARIANT: Sigma_d = phi * V_d  (ONE scalar, shape borrowed from V).
#
# The CellRegMap / CASTIE-style shortcut: the context random effect gets a single
# variance component multiplied by a FIXED structure taken from the context
# design (there K .* EE'; here V_d, whose shape IS the context cross-product
# structure).  The donor-level marginal covariance becomes
#     Sigma_d + V_d = (1 + phi) V_d
# so only phi is estimated and the SHAPE of the biological covariance is assumed
# rather than measured.  Returns W_list directly: there is no single Sigma.
# -----------------------------------------------------------------------------
nulllock_scalarV <- function(Theta_g, V_list, Zmat, keep = NULL, phi_init = 1) {
  if (!requireNamespace("RTMB", quietly = TRUE)) stop("RTMB required.")
  K1 <- nrow(Theta_g); D <- ncol(Theta_g); q <- ncol(Zmat)
  if (is.null(keep)) keep <- rep(TRUE, q * K1)
  nb <- sum(keep)
  XD <- .Xd_list(Zmat, K1, keep)

  dat <- list(Theta = Theta_g, V = V_list, XD = XD, K1 = K1, D = D)
  par <- list(b = numeric(nb), log_phi = log(phi_init))

  nll <- function(p) {
    RTMB::getAll(p, dat)
    k <- 1 + exp(log_phi)
    f <- 0
    for (d in seq_len(D)) {
      mu <- XD[[d]] %*% b
      f  <- f - RTMB::dmvnorm(Theta[, d], mu = mu, Sigma = k * V[[d]], log = TRUE)
    }
    f
  }
  obj <- RTMB::MakeADFun(nll, par, random = "b", silent = TRUE)
  opt <- tryCatch(nlminb(obj$par, obj$fn, obj$gr), error = function(e) NULL)
  if (is.null(opt)) return(NULL)
  phi <- exp(as.numeric(opt$par[grepl("^log_phi", names(opt$par))]))
  list(phi = phi, b = as.numeric(obj$env$parList()$b), keep = keep,
       structure = "scalar_V", npar = 1L,
       W_list = lapply(V_list, function(Vd) .safe_solve((1 + phi) * Vd)),
       conv = isTRUE(opt$convergence == 0))
}


build_W_list <- function(Sigma, V_list)
  lapply(V_list, function(Vd) .safe_solve(Sigma + Vd))


# =============================================================================
# STAGE 2 : Schur-complement cis screen
#   S_bb    = sum_d (z_d z_d') kron W_d          (SNP-independent, 1 inverse/gene)
#   t_b     = sum_d  z_d kron (W_d Theta_d)      (SNP-independent)
#   S_bg(s) = sum_d G_ds ( z_d kron W_d )
#   S_gg(s) = sum_d G_ds^2 W_d
#   t_g(s)  = sum_d G_ds  W_d Theta_d
#   Prec = S_gg - S_bg' S_bb^{-1} S_bg           <- FWL in the W-metric
# =============================================================================
stage2_screen <- function(Theta_g, W_list, Zmat, Gmat, keep = NULL) {
  K1 <- nrow(Theta_g); D <- ncol(Theta_g); q <- ncol(Zmat)
  S  <- ncol(Gmat);    K2 <- K1 * K1
  if (is.null(keep)) keep <- rep(TRUE, q * K1)
  nb <- sum(keep)
  stopifnot(nrow(Gmat) == D, nrow(Zmat) == D)

  Sbb <- matrix(0, nb, nb); tb <- numeric(nb)
  Wflat <- matrix(0, D, K2); M <- matrix(0, D, nb * K1); U <- matrix(0, D, K1)
  for (d in seq_len(D)) {
    W <- W_list[[d]]; z <- Zmat[d, ]
    u <- as.numeric(W %*% Theta_g[, d])
    Wflat[d, ] <- as.vector(W); U[d, ] <- u
    M[d, ] <- as.vector(kronecker(matrix(z, ncol = 1), W)[keep, , drop = FALSE])
    Sbb <- Sbb + kronecker(tcrossprod(z), W)[keep, keep, drop = FALSE]
    tb  <- tb  + as.numeric(kronecker(matrix(z, ncol = 1),
                                      matrix(u, ncol = 1))[keep, ])
  }
  Sbb_inv <- .safe_solve(Sbb)
  if (is.null(Sbb_inv)) stop("S_bb singular: nuisance design rank deficient.")
  Sbb_inv_tb <- as.numeric(Sbb_inv %*% tb)

  Mall   <- crossprod(Gmat, M)              # GEMM 1
  Sggall <- crossprod(Gmat * Gmat, Wflat)   # GEMM 2
  tgall  <- crossprod(Gmat, U)              # GEMM 3

  beta <- matrix(NA_real_, K1, S); se <- matrix(NA_real_, K1, S)
  chisq <- rep(NA_real_, S)
  for (s in seq_len(S)) {
    Sbg  <- matrix(Mall[s, ], nb, K1)
    Prec <- matrix(Sggall[s, ], K1, K1) - crossprod(Sbg, Sbb_inv %*% Sbg)
    Prec <- (Prec + t(Prec)) / 2
    Vb   <- .safe_solve(Prec); if (is.null(Vb)) next
    bh   <- as.numeric(Vb %*% (tgall[s, ] - as.numeric(crossprod(Sbg, Sbb_inv_tb))))
    dv   <- diag(Vb); if (any(dv <= 0)) next
    beta[, s] <- bh; se[, s] <- sqrt(dv)
    chisq[s]  <- as.numeric(t(bh) %*% Prec %*% bh)
  }
  Z <- beta / se
  list(beta = beta, se = se, Z = Z, chisq = chisq,
       pval_joint   = pchisq(chisq, df = K1, lower.tail = FALSE),
       pval_context = 2 * pnorm(-abs(Z)))
}

# Full joint GLS for ONE SNP: beta plus its FULL covariance (needed for
# contrasts), optionally a sandwich covariance that stays valid when the
# working Sigma is misspecified (e.g. diagonal fitted against correlated
# truth).  Also the algebraic-equivalence reference for stage2_screen.
stage2_beta_vcov <- function(Theta_g, W_list, Zmat, g_vec, keep = NULL,
                             robust = FALSE) {
  K1 <- nrow(Theta_g); D <- ncol(Theta_g); q <- ncol(Zmat); I <- diag(K1)
  if (is.null(keep)) keep <- rep(TRUE, q * K1)
  nb <- sum(keep); P <- nb + K1
  XD <- .Xd_list(Zmat, K1, keep)
  A <- matrix(0, P, P); rhs <- numeric(P); Ad_list <- vector("list", D)
  for (d in seq_len(D)) {
    Ad <- cbind(XD[[d]], g_vec[d] * I); Ad_list[[d]] <- Ad
    AW <- crossprod(Ad, W_list[[d]])
    A   <- A   + AW %*% Ad
    rhs <- rhs + as.numeric(AW %*% Theta_g[, d])
  }
  Ai <- .safe_solve(A); if (is.null(Ai)) return(NULL)
  coefs <- as.numeric(Ai %*% rhs); sel <- (nb + 1):P
  Vfull <- Ai
  if (robust) {
    B <- matrix(0, P, P)
    for (d in seq_len(D)) {
      e  <- Theta_g[, d] - as.numeric(Ad_list[[d]] %*% coefs)
      sc <- as.numeric(crossprod(Ad_list[[d]], W_list[[d]] %*% e))
      B  <- B + tcrossprod(sc)
    }
    Vfull <- Ai %*% B %*% Ai
  }
  list(beta = coefs[sel], Var = Vfull[sel, sel, drop = FALSE],
       b = coefs[seq_len(nb)], robust = robust)
}

# Contrast beta_j - beta_k from a stage2_beta_vcov() fit.  This is the test an
# unstructured / low-rank Sigma is actually for: Var(b_j - b_k) shrinks only
# when Cov(b_j, b_k) is modelled.
stage2_contrast <- function(fit, j, k) {
  est <- fit$beta[j] - fit$beta[k]
  v   <- fit$Var[j, j] + fit$Var[k, k] - 2 * fit$Var[j, k]
  if (!is.finite(v) || v <= 0) return(c(est = est, se = NA, z = NA, p = NA))
  se <- sqrt(v); z <- est / se
  c(est = est, se = se, z = z, p = 2 * pnorm(-abs(z)))
}

# -----------------------------------------------------------------------------
# UNLOCKED two-stage: Sigma re-estimated jointly with [b, beta] at THIS SNP.
# REML via RTMB -- declaring b and beta as `random` makes the Laplace integral
# over them exact (the nll is quadratic in both), so the outer objective is the
# restricted likelihood.  Point estimates and SEs are then the closed-form GLS
# quantities at the REML Sigma, the convention lme4/glmmTMB use.
#
# This is the per-SNP two-stage estimator: same Stage 1 input as the locked
# screen, but no reuse of Sigma across SNPs, so no GEMM assembly is possible.
# Sigma_init defaults to a COLD start; pass the locked Sigma to warm-start it.
# -----------------------------------------------------------------------------
twostage_unlocked_snp <- function(Theta_g, V_list, Zmat, g_vec,
                                  structure = "diag", rank = 2L, keep = NULL,
                                  Sigma_init = NULL) {
  if (!requireNamespace("RTMB", quietly = TRUE)) stop("RTMB required.")
  K1 <- nrow(Theta_g); D <- ncol(Theta_g); q <- ncol(Zmat)
  if (is.null(keep)) keep <- rep(TRUE, q * K1)
  nb <- sum(keep)
  XD <- .Xd_list(Zmat, K1, keep)
  spec <- sigma_spec(structure, K1, rank)
  if (is.null(Sigma_init)) Sigma_init <- diag(0.25, K1)   # cold

  dat <- list(Theta = Theta_g, V = V_list, XD = XD, Gv = g_vec, K1 = K1, D = D)
  par <- list(b = numeric(nb), beta = numeric(K1),
              Spar = spec$init(Sigma_init))

  nll <- function(p) {
    RTMB::getAll(p, dat)
    Sigma <- spec$unpack(Spar)
    f <- 0
    for (d in seq_len(D)) {
      mu <- XD[[d]] %*% b + Gv[d] * beta
      f  <- f - RTMB::dmvnorm(Theta[, d], mu = mu,
                              Sigma = Sigma + V[[d]], log = TRUE)
    }
    f
  }
  obj <- RTMB::MakeADFun(nll, par, random = c("b", "beta"), silent = TRUE)
  opt <- tryCatch(nlminb(obj$par, obj$fn, obj$gr), error = function(e) NULL)
  if (is.null(opt)) return(NULL)
  Sg  <- as.matrix(spec$unpack(opt$par[grepl("^Spar", names(opt$par))]))
  fit <- stage2_beta_vcov(Theta_g, build_W_list(Sg, V_list), Zmat, g_vec, keep)
  if (is.null(fit)) return(NULL)
  c(fit, list(Sigma = Sg, conv = isTRUE(opt$convergence == 0)))
}


# FastQTL-style permutation of the gene-level min-p.  resid_z residualises G
# against the nuisance design first so permuting does not destroy the real
# G <-> C correlation structure.
stage2_permute_minp <- function(Theta_g, W_list, Zmat, Gmat, nperm = 1000L,
                                keep = NULL, resid_z = TRUE, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  D <- nrow(Gmat)
  Guse <- if (resid_z)
    (diag(D) - Zmat %*% solve(crossprod(Zmat), t(Zmat))) %*% Gmat else Gmat
  vapply(seq_len(nperm), function(b) {
    p <- sample.int(D)
    min(stage2_screen(Theta_g, W_list, Zmat,
                      Guse[p, , drop = FALSE], keep)$pval_joint, na.rm = TRUE)
  }, numeric(1))
}


# =============================================================================
# One gene, end to end
# =============================================================================
delta_run_gene <- function(s1, g, Zmat, Gmat, keep = NULL,
                           structure = "diag", rank = 2L, min_donors = 20L) {
  sl <- gene_slice(s1, g)
  if (length(sl$donors) < min_donors) return(NULL)
  Zd <- Zmat[sl$donors, , drop = FALSE]
  Gd <- Gmat[sl$donors, , drop = FALSE]
  nl <- nulllock_reml(sl$Theta, sl$V, Zd, keep, structure = structure, rank = rank)
  Wl <- build_W_list(nl$Sigma, sl$V)
  scr <- stage2_screen(sl$Theta, Wl, Zd, Gd, keep)
  c(scr, list(Sigma = nl$Sigma, structure = nl$structure, npar = nl$npar,
              W_list = Wl, Theta = sl$Theta, Zmat = Zd, Gmat = Gd,
              donors = sl$donors, n_donor = length(sl$donors)))
}
