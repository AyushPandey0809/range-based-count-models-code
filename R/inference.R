# =============================================================================
# Inference: sandwich covariance for M-estimators, coefficient tables
# =============================================================================

# For an M-estimator maximising sum_i m_i(theta):
#   A = Hessian of the negative objective, B = sum_i s_i s_i' (s_i = per-observation score),
#   V_sandwich = A^-1 B A^-1,  V_model = A^-1 (valid only for a correct likelihood).
# obj must provide fn (negative objective), gr and scores(theta) (n x k matrix).
# hess_min_eig is the smallest eigenvalue of A / n, a check on identification.
sandwich_vcov <- function(theta, obj) {
  k <- length(theta)
  H <- optimHess(theta, obj$fn, obj$gr, control = list(ndeps = rep(1e-4, k)))
  H <- (H + t(H)) / 2
  S <- obj$scores(theta)
  Hinv <- tryCatch(solve(H), error = function(e) matrix(NA_real_, k, k))
  V <- Hinv %*% crossprod(S) %*% Hinv
  dimnames(V) <- dimnames(Hinv) <- list(names(theta), names(theta))
  eig <- tryCatch(eigen(H, symmetric = TRUE, only.values = TRUE)$values, error = function(e) NA_real_)
  list(vcov_sandwich = V, vcov_model = Hinv, hess_min_eig = min(eig) / nrow(S))
}

# One row per mean coefficient and dispersion parameter. SEs of a dispersion
# parameter d come from log_d by the delta method: se(d) = d * se(log d).
coef_table <- function(fit) {
  se <- function(V, nm) {
    if (is.null(V) || !(nm %in% rownames(V))) return(NA_real_)
    sqrt(max(V[nm, nm], 0))
  }
  b_names <- names(fit$beta)
  out <- data.frame(term = b_names, estimate = unname(fit$beta),
                    se_sandwich = vapply(b_names, function(nm) se(fit$vcov_sandwich, nm), 0),
                    se_model = vapply(b_names, function(nm) se(fit$vcov_model, nm), 0),
                    row.names = NULL)
  d_names <- names(fit$disp)
  if (length(d_names)) {
    d <- data.frame(term = d_names, estimate = unname(fit$disp),
                    se_sandwich = unname(fit$disp) * vapply(d_names, function(nm) se(fit$vcov_sandwich, paste0("log_", nm)), 0),
                    se_model = unname(fit$disp) * vapply(d_names, function(nm) se(fit$vcov_model, paste0("log_", nm)), 0),
                    row.names = NULL)
    out <- rbind(out, d)
  }
  out
}
