# =============================================================================
# Range (window) estimators fR / pB / uRp
# =============================================================================
# The window objective is sum_i log P(Y_i in [lo_i, hi_i]) under NB2, with
#   w_i = max(R, floor(p / 100 * y_i)),  lo_i = max(0, y_i - w_i),  hi_i = y_i + w_i.
# R = p = 0 gives NB2; p = 0 gives fR; R = 0 gives pB; both > 0 give uRp. Each
# window probability is a difference of NB CDFs (O(1) per observation) instead of
# a sum of pmf terms. X1 always includes the intercept column "Intercept".
# =============================================================================

# theta:  parameters on the optimisation scale (log alpha first)
# beta:   mean-model coefficients, named like the columns of X1
# disp:   alpha on its natural scale
# dists:  function(X1new) -> list with the NB2 predictive distribution (see nb_dist)
new_fit <- function(theta, beta, disp, dists, converged, value = NA_real_,
                    vcov_sandwich = NULL, vcov_model = NULL, hess_min_eig = NA_real_) {
  list(theta = theta, beta = beta, disp = disp, dists = dists, converged = converged,
       value = value, vcov_sandwich = vcov_sandwich, vcov_model = vcov_model,
       hess_min_eig = hess_min_eig)
}

# ---- predictive distribution -------------------------------------------------------
# A distribution holds the predictive mean and vectorised logpmf(k, i), cdf(k, i)
# and quantile(p, i), where i indexes the prediction rows.

nb_dist <- function(mu, size) {
  size <- rep_len(size, length(mu))
  list(mean     = mu,
       logpmf   = function(k, i) dnbinom(k, size[i], mu = mu[i], log = TRUE),
       cdf      = function(k, i) pnbinom(k, size[i], mu = mu[i]),
       quantile = function(p, i) qnbinom(p, size[i], mu = mu[i]))
}

nb2_dist <- function(mu, alpha) nb_dist(mu, 1 / alpha)

# ---- window objective --------------------------------------------------------------

window_bounds <- function(y, R, p) {
  w <- pmax(R, floor(p / 100 * y))
  list(lo = pmax(0, y - w), hi = y + w)
}

# log(1 - exp(-x)) for x >= 0, accurate at both ends
log1mexp <- function(x) ifelse(x > log(2), log1p(-exp(-x)), log(-expm1(-x)))

LOG_P_FLOOR <- -1e4  # guards against a window probability that underflows to 0

# log P(lo <= Y <= hi) for Y ~ NB(mu, size). Windows below the mean use lower-tail
# CDFs and windows reaching the mean use upper-tail CDFs, so neither difference
# cancels catastrophically.
window_logp <- function(lo, hi, mu, size) {
  n <- length(mu)
  size <- rep_len(size, n)
  out <- numeric(n)
  point <- lo == hi
  if (any(point)) out[point] <- dnbinom(hi[point], size[point], mu = mu[point], log = TRUE)
  i <- which(!point & hi < mu)
  if (length(i)) {
    lF_hi <- pnbinom(hi[i], size[i], mu = mu[i], log.p = TRUE)
    lF_lo <- rep(-Inf, length(i))
    j <- lo[i] > 0
    if (any(j)) lF_lo[j] <- pnbinom(lo[i][j] - 1, size[i][j], mu = mu[i][j], log.p = TRUE)
    out[i] <- lF_hi + log1mexp(lF_hi - lF_lo)
  }
  i <- which(!point & hi >= mu)
  if (length(i)) {
    lS_hi <- pnbinom(hi[i], size[i], mu = mu[i], lower.tail = FALSE, log.p = TRUE)
    lS_lo <- rep(0, length(i))
    j <- lo[i] > 0
    if (any(j)) lS_lo[j] <- pnbinom(lo[i][j] - 1, size[i][j], mu = mu[i][j], lower.tail = FALSE, log.p = TRUE)
    out[i] <- lS_lo + log1mexp(lS_lo - lS_hi)
  }
  pmax(out, LOG_P_FLOOR)
}

# d log P(lo <= Y <= hi) / d eta, eta = log mu. Uses dF(b)/dmu = -f(b) (b + r) / (mu + r)
# for the NB CDF with size r. For lo = hi this reduces to the NB2 score (y - mu) / (1 + alpha mu).
window_dlogp_deta <- function(lo, hi, mu, size, logp) {
  size <- rep_len(size, length(mu))
  a <- dnbinom(hi, size, mu = mu, log = TRUE) + log(hi + size) - logp
  b <- rep(-Inf, length(mu))
  j <- lo > 0
  if (any(j)) b[j] <- dnbinom(lo[j] - 1, size[j], mu = mu[j], log = TRUE) + log(lo[j] - 1 + size[j]) - logp[j]
  -(mu / (mu + size)) * (exp(a) - exp(b))
}

# Objective (negative sum), gradient, and per-observation scores in theta = (log alpha, beta).
# The log alpha derivative is a central difference; the beta derivatives are analytic.
window_objective <- function(y, X1, R, p) {
  b <- window_bounds(y, R, p)
  lo <- b$lo
  hi <- b$hi
  scores <- function(th, h = 1e-5) {
    mu <- exp(drop(X1 %*% th[-1]))
    size <- exp(-th[[1]])
    lp <- window_logp(lo, hi, mu, size)
    s_eta <- window_dlogp_deta(lo, hi, mu, size, lp)
    s_la <- (window_logp(lo, hi, mu, exp(-(th[[1]] + h))) -
             window_logp(lo, hi, mu, exp(-(th[[1]] - h)))) / (2 * h)
    cbind(s_la, X1 * s_eta)
  }
  list(
    logp   = function(th) window_logp(lo, hi, exp(drop(X1 %*% th[-1])), exp(-th[[1]])),
    fn     = function(th) {
      v <- -sum(window_logp(lo, hi, exp(drop(X1 %*% th[-1])), exp(-th[[1]])))
      if (is.finite(v)) v else 1e300
    },
    gr     = function(th) -colSums(scores(th)),
    scores = scores)
}

# ---- fitting ---------------------------------------------------------------------------

# Fit object with the NB2 predictive distribution and, optionally, sandwich and
# model-based covariances (sandwich_vcov() in R/inference.R)
nb2_family_fit <- function(theta, obj, converged, value, sandwich) {
  beta <- theta[-1]
  alpha <- exp(theta[[1]])
  inf <- if (sandwich) sandwich_vcov(theta, obj) else list()
  new_fit(theta, beta, disp = c(alpha = alpha),
          dists = function(X1new) list(nb2_dist(exp(drop(X1new %*% beta)), alpha)),
          converged = converged, value = value,
          vcov_sandwich = inf$vcov_sandwich, vcov_model = inf$vcov_model,
          hess_min_eig = inf$hess_min_eig %||% NA_real_)
}

# start = c(log_alpha, beta)
fit_window <- function(y, X1, R, p, start, sandwich = FALSE) {
  obj <- window_objective(y, X1, R, p)
  opt <- optim(start, obj$fn, obj$gr, method = "BFGS",
               control = list(maxit = 1000, reltol = 1e-10))
  theta <- setNames(opt$par, c("log_alpha", colnames(X1)))
  nb2_family_fit(theta, obj, opt$convergence == 0, opt$value, sandwich)
}

# Starting values: Poisson coefficients and log alpha = 0
poisson_start <- function(y, X1) {
  b <- tryCatch(suppressWarnings(glm.fit(X1, y, family = poisson(),
                                         control = glm.control(maxit = 100))$coefficients),
                error = function(e) NULL)
  if (is.null(b) || any(!is.finite(b))) b <- c(log(mean(y) + 0.5), rep(0, ncol(X1) - 1))
  setNames(c(0, b), c("log_alpha", colnames(X1)))
}
