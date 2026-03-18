#' Correcting SAR Inference for Rho-Estimation Uncertainty
#'
#' The standard two-step procedure in SAR models understates standard
#' errors for beta. This package provides VIF and SANI corrections.
#'
#' @name sarsani-package
#' @docType package
NULL


# ======================================================================
#  Top-level API: correct_sar()
# ======================================================================

#' Correct a fitted SAR model for sarsani
#'
#' Works with spatialreg::lagsarlm() output or raw matrices.
#'
#' @param model A fitted SAR model from spatialreg::lagsarlm(),
#'   or NULL if using raw matrices.
#' @param W Spatial weights matrix (n x n, row-normalized).
#'   Extracted from model if NULL.
#' @param X Design matrix (n x p, with intercept). Extracted from model if NULL.
#' @param y Response vector. Extracted from model if NULL.
#' @param rho_hat Estimated rho. Extracted from model if NULL.
#' @param method "vif" (instant) or "sani" (~10s) or "both".
#' @param test_idx Column index to test (1 = first non-intercept in R).
#'   Use "all" to test all non-intercept coefficients.
#' @param sani_draws Number of spherical draws for SANI.
#' @param sani_seeds Number of independent SANI runs to average.
#' @param verbose Print results.
#'
#' @return A list (or list of lists for test_idx="all") with components:
#'   beta_hat, se_naive, se_vif, se_sani, t_naive, t_vif, t_sani,
#'   vif_factor, sani_factor, diagnostics.
#'
#' @examples
#' \dontrun{
#' library(spatialreg)
#' model <- lagsarlm(crime ~ income + hoval, data=columbus,
#'                   listw=col.listw)
#' correct_sar(model)
#'
#' # Or with raw matrices:
#' W <- make_rook_W(7)
#' n <- 49
#' X <- cbind(1, rnorm(n))
#' y <- solve(diag(n) - 0.3*W) %*% (X %*% c(1, 0.5) + rnorm(n))
#' rho_test(W, X, y, rho_hat=0.3)
#' }
#'
#' @export
correct_sar <- function(model, method = "vif", test_idx = "all",
                         sani_draws = 300, sani_seeds = 3,
                         verbose = TRUE) {
  ext <- .extract_from_model(model)
  W <- ext$W; X <- ext$X; y <- ext$y; rho_hat <- ext$rho_hat
  var_names <- ext$var_names

  if (identical(test_idx, "all")) {
    results <- rho_test_all(W, X, y, rho_hat = rho_hat, method = method,
                            sani_draws = sani_draws, sani_seeds = sani_seeds,
                            verbose = FALSE)
    for (i in seq_along(results)) {
      if (!is.null(var_names) && i + 1 <= length(var_names)) {
        results[[i]]$var_name <- var_names[i + 1]
      }
    }
    if (verbose) .print_table(results, method)
    return(invisible(results))
  } else {
    r <- rho_test(W, X, y, rho_hat = rho_hat, method = method,
                  test_idx = test_idx, sani_draws = sani_draws,
                  sani_seeds = sani_seeds, verbose = verbose)
    return(invisible(r))
  }
}


.extract_from_model <- function(model) {
  # spatialreg::lagsarlm
  if (inherits(model, "Sarlm") || inherits(model, "sarlm")) {
    rho_hat <- model$rho
    X <- model.matrix(model)
    y <- model$y
    if (is.null(y)) y <- model$tary
    var_names <- colnames(X)

    # Get W from listw
    if (!is.null(model$listw)) {
      W <- as.matrix(listw2mat(model$listw))
    } else if (!is.null(attr(model, "listw_style"))) {
      stop("Cannot extract W. Pass W directly to rho_test().")
    } else {
      stop("Cannot extract W from model. Use rho_test(W, X, y, rho_hat).")
    }
    return(list(W = W, X = X, y = as.numeric(y),
                rho_hat = rho_hat, var_names = var_names))
  }

  # list input
  if (is.list(model) && all(c("W", "X", "y", "rho_hat") %in% names(model))) {
    return(list(W = as.matrix(model$W), X = as.matrix(model$X),
                y = as.numeric(model$y), rho_hat = model$rho_hat,
                var_names = model$var_names))
  }

  stop("Cannot extract SAR components. Supported: spatialreg::lagsarlm(), ",
       "or list with elements W, X, y, rho_hat. ",
       "Or use rho_test(W, X, y, rho_hat) directly.")
}


# ======================================================================
#  Core API
# ======================================================================

#' Test and correct for sarsani
#'
#' @param W Row-normalized spatial weights matrix (n x n).
#' @param X Design matrix (n x p, include intercept as column 1).
#' @param y Response vector (length n).
#' @param rho_hat Estimated rho. If NULL, estimated by profile MLE.
#' @param method "vif", "sani", or "both".
#' @param test_idx Column index to test (1-based; 2 = first non-intercept).
#' @param sani_draws Spherical draws for SANI.
#' @param sani_seeds Independent SANI runs.
#' @param verbose Print output.
#'
#' @return List with beta_hat, se_naive, se_vif, se_sani, t_naive,
#'   t_vif, t_sani, vif_factor, sani_factor, diagnostics.
#' @export
rho_test <- function(W, X, y, rho_hat = NULL, method = "both",
                     test_idx = 2, sani_draws = 300, sani_seeds = 3,
                     verbose = TRUE) {
  W <- as.matrix(W); X <- as.matrix(X); y <- as.numeric(y)
  n <- nrow(W); p <- ncol(X); nu <- n - p

  stopifnot(nrow(W) == ncol(W), nrow(X) == n, length(y) == n)
  stopifnot(test_idx >= 1, test_idx <= p, nu > 2)
  stopifnot(method %in% c("vif", "sani", "both"))

  # Eigenvalues of W
  w_eigs <- eigen(W, only.values = TRUE)$values

  # Estimate rho if needed
  if (is.null(rho_hat)) {
    rho_hat <- .profile_mle(y, X, W, w_eigs)
  }

  # Precompute
  XtX_inv <- solve(crossprod(X))
  MX <- diag(n) - X %*% XtX_inv %*% t(X)

  # Plug-in inference
  A_hat <- diag(n) - rho_hat * W
  Ay <- A_hat %*% y
  beta_hat <- XtX_inv %*% crossprod(X, Ay)
  e <- Ay - X %*% beta_hat
  sigma2 <- as.numeric(crossprod(e)) / nu
  d <- XtX_inv[test_idx, test_idx]
  se_naive <- sqrt(sigma2 * d)
  t_naive <- beta_hat[test_idx] / se_naive

  V0 <- nu / (nu - 2)

  # VIF
  vif_res <- .compute_vif(W, X, MX, XtX_inv, rho_hat, test_idx, n, nu)
  vif_val <- vif_res$V_vif
  vif_factor <- sqrt(max(vif_val / V0, 1.0))
  se_vif <- se_naive * vif_factor
  t_vif <- beta_hat[test_idx] / se_vif

  # SANI
  se_sani <- t_sani <- sani_factor <- sani_val <- NULL
  if (method %in% c("sani", "both")) {
    sani_val <- .compute_sani(W, X, MX, XtX_inv, y, w_eigs,
                               rho_hat, test_idx, n, p, nu,
                               nt = 10, ns = 10, ni = sani_draws,
                               n_avg = sani_seeds)
    sani_factor <- sqrt(max(sani_val / V0, 1.0))
    se_sani <- se_naive * sani_factor
    t_sani <- beta_hat[test_idx] / se_sani
  }

  result <- list(
    beta_hat = beta_hat[test_idx],
    se_naive = se_naive, se_vif = se_vif, se_sani = se_sani,
    t_naive = t_naive, t_vif = t_vif, t_sani = t_sani,
    vif_factor = vif_factor, sani_factor = sani_factor,
    rho_hat = rho_hat, V0 = V0, V_vif = vif_val, V_sani = sani_val,
    qG0q = vif_res$qG0q, n = n, p = p, nu = nu, test_idx = test_idx,
    diagnostics = vif_res$diagnostics
  )
  class(result) <- "rho_test_result"

  if (verbose) print(result)
  invisible(result)
}


#' Test all non-intercept coefficients
#' @inheritParams rho_test
#' @return List of rho_test_result objects.
#' @export
rho_test_all <- function(W, X, y, rho_hat = NULL, method = "both",
                          sani_draws = 300, sani_seeds = 3,
                          verbose = TRUE) {
  p <- ncol(X)
  results <- vector("list", p - 1)
  for (j in 2:p) {
    results[[j - 1]] <- rho_test(W, X, y, rho_hat = rho_hat,
                                  method = method, test_idx = j,
                                  sani_draws = sani_draws,
                                  sani_seeds = sani_seeds,
                                  verbose = FALSE)
    cn <- colnames(X)
    if (!is.null(cn)) results[[j - 1]]$var_name <- cn[j]
  }
  if (verbose) .print_table(results, method)
  invisible(results)
}


#' Quick VIF SE multiplier (does not require y)
#' @param W Spatial weights matrix.
#' @param X Design matrix.
#' @param rho_hat Estimated rho.
#' @param test_idx Column to test (1-based, default 2).
#' @return SE multiplier (>= 1.0).
#' @export
vif_correction <- function(W, X, rho_hat, test_idx = 2) {
  W <- as.matrix(W); X <- as.matrix(X)
  n <- nrow(W); p <- ncol(X); nu <- n - p
  XtX_inv <- solve(crossprod(X))
  MX <- diag(n) - X %*% XtX_inv %*% t(X)
  vif_res <- .compute_vif(W, X, MX, XtX_inv, rho_hat, test_idx, n, nu)
  V0 <- nu / (nu - 2)
  sqrt(max(vif_res$V_vif / V0, 1.0))
}


# ======================================================================
#  Print methods
# ======================================================================

#' @export
print.rho_test_result <- function(x, ...) {
  cat("\n")
  cat(strrep("=", 64), "\n")
  cat("  SARSANI Correction for SAR Model\n")
  cat(strrep("=", 64), "\n")
  cat(sprintf("  n = %d,  p = %d,  nu = %d\n", x$n, x$p, x$nu))
  cat(sprintf("  rho_hat = %.4f\n", x$rho_hat))
  cat(sprintf("  Testing: beta[%d] = 0\n\n", x$test_idx))

  has_sani <- !is.null(x$se_sani)
  cat(sprintf("  %-20s %10s %10s", "", "Naive", "VIF"))
  if (has_sani) cat(sprintf(" %10s", "SANI"))
  cat("\n")
  cat(sprintf("  %s %s %s", strrep("-", 20), strrep("-", 10), strrep("-", 10)))
  if (has_sani) cat(sprintf(" %s", strrep("-", 10)))
  cat("\n")

  cat(sprintf("  %-20s %10.4f\n", "beta_hat", x$beta_hat))

  cat(sprintf("  %-20s %10.4f %10.4f", "Std. Error", x$se_naive, x$se_vif))
  if (has_sani) cat(sprintf(" %10.4f", x$se_sani))
  cat("\n")

  cat(sprintf("  %-20s %10.4f %10.4f", "t-statistic", x$t_naive, x$t_vif))
  if (has_sani) cat(sprintf(" %10.4f", x$t_sani))
  cat("\n")

  p_naive <- 2 * pt(abs(x$t_naive), df = x$nu, lower.tail = FALSE)
  p_vif <- 2 * pt(abs(x$t_vif), df = x$nu, lower.tail = FALSE)
  cat(sprintf("  %-20s %10.4f %10.4f", "p-value", p_naive, p_vif))
  if (has_sani) {
    p_sani <- 2 * pt(abs(x$t_sani), df = x$nu, lower.tail = FALSE)
    cat(sprintf(" %10.4f", p_sani))
  }
  cat("\n\n")

  cat(sprintf("  SE multiplier (VIF):  %.4f  (variance +%.2f%%)\n",
              x$vif_factor, (x$vif_factor^2 - 1) * 100))
  if (has_sani) {
    cat(sprintf("  SE multiplier (SANI): %.4f  (variance +%.2f%%)\n",
                x$sani_factor, (x$sani_factor^2 - 1) * 100))
  }
  cat(sprintf("\n  VIF captures ~40-52%% of true correction\n"))
  cat(strrep("=", 64), "\n\n")
  invisible(x)
}


.print_table <- function(results, method) {
  r0 <- results[[1]]
  has_sani <- !is.null(r0$se_sani)
  cat("\n")
  cat(strrep("=", 72), "\n")
  cat("  SARSANI Correction: All Coefficients\n")
  cat(strrep("=", 72), "\n")
  cat(sprintf("  n = %d,  p = %d,  rho_hat = %.4f\n\n", r0$n, r0$p, r0$rho_hat))
  cat(sprintf("  %5s %9s %9s %9s %9s %9s %8s %4s\n",
              "Coef", "beta", "SE(naiv)", "SE(corr)", "t(naiv)", "t(corr)", "p(corr)", ""))
  cat("  ", strrep("-", 62), "\n")

  for (r in results) {
    t_corr <- if (has_sani) r$t_sani else r$t_vif
    se_corr <- if (has_sani) r$se_sani else r$se_vif
    p_corr <- 2 * pt(abs(t_corr), df = r$nu, lower.tail = FALSE)
    sig <- if (p_corr < 0.01) "***" else if (p_corr < 0.05) "**" else
      if (p_corr < 0.10) "*" else ""
    name <- if (!is.null(r$var_name)) r$var_name else as.character(r$test_idx)
    cat(sprintf("  %5s %9.4f %9.4f %9.4f %9.4f %9.4f %8.4f %4s\n",
                name, r$beta_hat, r$se_naive, se_corr,
                r$t_naive, t_corr, p_corr, sig))
  }
  cat("\n", strrep("=", 72), "\n")
}


# ======================================================================
#  Internal: Profile MLE
# ======================================================================

.log_det_A <- function(rho, w_eigs) {
  sum(log(abs(1.0 - rho * w_eigs)))
}

.profile_loglik <- function(rho, y, X, W, MX, w_eigs, n) {
  Ay <- y - rho * (W %*% y)
  e <- MX %*% Ay
  sse <- as.numeric(crossprod(e))
  if (sse <= 0) return(-1e20)
  .log_det_A(rho, w_eigs) - 0.5 * n * log(sse)
}

.profile_mle <- function(y, X, W, w_eigs) {
  n <- length(y)
  XtX_inv <- solve(crossprod(X))
  MX <- diag(n) - X %*% XtX_inv %*% t(X)
  re <- Re(w_eigs)
  pos <- re[re > 1e-10]; neg <- re[re < -1e-10]
  rho_max <- if (length(pos) > 0) 1/max(pos) else 5.0
  rho_min <- if (length(neg) > 0) 1/min(neg) else -5.0
  lo <- rho_min + 0.01; hi <- rho_max - 0.01

  opt <- optimize(function(r) -.profile_loglik(r, y, X, W, MX, w_eigs, n),
                  interval = c(lo, hi))
  opt$minimum
}


# ======================================================================
#  Internal: VIF
# ======================================================================

.compute_vif <- function(W, X, MX, XtX_inv, rho_hat, test_idx, n, nu) {
  V0 <- nu / (nu - 2)
  A0inv <- solve(diag(n) - rho_hat * W)
  G0 <- W %*% A0inv

  c_vec <- numeric(ncol(X)); c_vec[test_idx] <- 1.0
  d <- as.numeric(t(c_vec) %*% XtX_inv %*% c_vec)
  q <- X %*% (XtX_inv %*% c_vec) / sqrt(d)

  Am <- MX %*% G0 %*% MX
  qGq <- as.numeric(t(q) %*% G0 %*% q)

  EA2 <- (nu / (nu - 2)) * as.numeric(t(q) %*% G0 %*% t(G0) %*% q) -
    (2 / (nu - 2)) * as.numeric(t(q) %*% G0 %*% MX %*% t(G0) %*% q)
  trMG <- sum(diag(MX %*% G0))
  E2AB <- -2.0 * qGq * trMG / (nu - 2)
  trAm <- sum(diag(Am))
  trAAt <- sum(diag(Am %*% t(Am)))
  trA2 <- sum(diag(Am %*% Am))
  EB2 <- (trAm^2 + trAAt + trA2) / ((nu - 2) * (nu + 2))
  EZp2 <- EA2 + E2AB + EB2

  trG2 <- sum(diag(G0 %*% G0))
  trMGGt <- sum(diag(MX %*% G0 %*% t(G0)))
  IP <- trG2 + (n / nu) * trMGGt -
    2 * n / (nu * (nu + 2)) * (trAm^2 + trAAt + trA2)

  V_vif <- V0 + EZp2 / max(IP, 1e-10)

  list(V_vif = V_vif, qG0q = qGq,
       diagnostics = list(EZp2 = EZp2, IP = IP, V0 = V0))
}


# ======================================================================
#  Internal: SANI
# ======================================================================

.compute_sani <- function(W, X, MX, XtX_inv, y, w_eigs,
                           rho_hat, test_idx, n, p, nu,
                           nt = 10, ns = 10, ni = 300, n_avg = 3) {
  A0inv <- solve(diag(n) - rho_hat * W)

  # Build bases
  c_vec <- numeric(p); c_vec[test_idx] <- 1.0
  d <- as.numeric(t(c_vec) %*% XtX_inv %*% c_vec)
  q <- X %*% (XtX_inv %*% c_vec) / sqrt(d)

  qr_X <- qr(X)
  Q_X <- qr.Q(qr_X)
  c_v <- crossprod(Q_X, q)
  Proj <- diag(p) - c_v %*% t(c_v)
  sv <- svd(Proj)
  mask <- sv$d > 1e-10
  Q_xi <- Q_X %*% sv$u[, mask, drop = FALSE]
  dim_xi <- sum(mask)

  eig_M <- eigen(MX, symmetric = TRUE)
  Q_theta <- eig_M$vectors[, eig_M$values > 0.5, drop = FALSE]

  # Gauss-Hermite nodes
  gh <- .gauss_hermite(nt)
  t_nodes <- sqrt(2) * gh$nodes
  t_weights <- gh$weights / sqrt(pi)

  # Chi-squared quadrature (Hermite fallback)
  gh_s <- .gauss_hermite(ns)
  s2_nodes <- 1.0 + sqrt(2.0 / nu) * sqrt(2.0) * gh_s$nodes
  s2_nodes <- pmax(s2_nodes, 1e-12)
  s_nodes <- sqrt(s2_nodes)
  s_weights <- gh_s$weights / sqrt(pi)

  re <- Re(w_eigs)
  pos <- re[re > 1e-10]; neg <- re[re < -1e-10]
  rho_max <- if (length(pos) > 0) 1/max(pos) else 5.0
  rho_min <- if (length(neg) > 0) 1/min(neg) else -5.0

  .t_sq <- function(rho, yy) {
    Ay <- yy - rho * (W %*% yy)
    b <- XtX_inv %*% crossprod(X, Ay)
    e <- Ay - X %*% b
    s2 <- as.numeric(crossprod(e)) / nu
    if (s2 <= 0) return(0)
    (b[test_idx] / sqrt(s2 * XtX_inv[test_idx, test_idx]))^2
  }

  .find_mle <- function(yy) {
    opt <- optimize(
      function(r) -.profile_loglik(r, yy, X, W, MX, w_eigs, n),
      interval = c(rho_min + 0.01, rho_max - 0.01))
    opt$minimum
  }

  vals <- numeric(n_avg)
  for (sa in seq_len(n_avg)) {
    set.seed(2025 + sa - 1)
    V <- 0
    for (it in seq_len(nt)) {
      for (js in seq_len(ns)) {
        t_val <- t_nodes[it]
        s_val <- s_nodes[js]
        z2_sum <- 0
        for (draw in seq_len(ni)) {
          xi <- if (dim_xi > 0) rnorm(dim_xi) else NULL
          z <- rnorm(nu); th <- z / sqrt(sum(z^2))

          eps <- t_val * q
          if (dim_xi > 0) eps <- eps + Q_xi %*% xi
          eps <- eps + s_val * sqrt(nu) * (Q_theta %*% th)

          yy <- A0inv %*% eps
          rhat <- .find_mle(yy)
          z2f <- .t_sq(rhat, yy)

          # Antithetic
          eps_a <- t_val * q
          if (dim_xi > 0) eps_a <- eps_a - Q_xi %*% xi
          eps_a <- eps_a + s_val * sqrt(nu) * (Q_theta %*% (-th))
          yy_a <- A0inv %*% eps_a
          rhat_a <- .find_mle(yy_a)
          z2a <- .t_sq(rhat_a, yy_a)

          z2_sum <- z2_sum + 0.5 * (z2f + z2a)
        }
        V <- V + t_weights[it] * s_weights[js] * (z2_sum / ni)
      }
    }
    vals[sa] <- V
  }
  mean(vals)
}


# ======================================================================
#  Utilities
# ======================================================================

.gauss_hermite <- function(n) {
  # Golub-Welsch algorithm for Gauss-Hermite quadrature
  i <- seq_len(n - 1)
  b <- sqrt(i / 2)
  J <- matrix(0, n, n)
  for (k in seq_along(b)) {
    J[k, k + 1] <- b[k]
    J[k + 1, k] <- b[k]
  }
  eig <- eigen(J, symmetric = TRUE)
  nodes <- eig$values
  weights <- eig$vectors[1, ]^2 * sqrt(pi)
  ord <- order(nodes)
  list(nodes = nodes[ord], weights = weights[ord])
}


#' Create a Rook contiguity weights matrix
#'
#' @param m Grid dimension (creates m x m grid with n = m^2 units).
#' @return Row-normalized n x n weights matrix.
#' @export
make_rook_W <- function(m) {
  n <- m^2
  W <- matrix(0, n, n)
  for (i in seq_len(m)) {
    for (j in seq_len(m)) {
      idx <- (i - 1) * m + j
      nbs <- integer(0)
      if (i > 1) nbs <- c(nbs, (i - 2) * m + j)
      if (i < m) nbs <- c(nbs, i * m + j)
      if (j > 1) nbs <- c(nbs, (i - 1) * m + j - 1)
      if (j < m) nbs <- c(nbs, (i - 1) * m + j + 1)
      W[idx, nbs] <- 1.0 / length(nbs)
    }
  }
  W
}
