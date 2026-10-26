# =============================================================================
# Formula interface to the range estimators
# =============================================================================
# fit_range(y ~ x1 + x2, data, R, p) maximises sum_i log P(Y_i in [lo_i, hi_i])
# under an NB2 model with log E[Y | x] = x'beta, where
#   w_i = max(R, floor(p / 100 * y_i)),  lo_i = max(0, y_i - w_i),  hi_i = y_i + w_i.
# R = p = 0 gives NB2; p = 0 gives fR; R = 0 gives pB; both > 0 give uRp.
# Needs R/estimators.R and R/inference.R.
# =============================================================================

# Design matrix with the intercept column named as the estimators expect
range_design <- function(terms, mf) {
  X1 <- model.matrix(terms, mf)
  colnames(X1)[colnames(X1) == "(Intercept)"] <- "Intercept"
  if (colnames(X1)[1] != "Intercept") stop("The model needs an intercept.")
  X1
}

# Returns the fit of fit_window() (beta, alpha, sandwich and model-based covariances,
# predictive distributions) plus what predict_range() needs.
fit_range <- function(formula, data, R = 0, p = 0, sandwich = TRUE) {
  mf <- model.frame(formula, data)
  y <- model.response(mf)
  if (any(y < 0 | y != round(y))) stop("The response must be non-negative integer counts.")
  tt <- terms(mf)
  X1 <- range_design(tt, mf)
  # Line searches can try extreme alpha, where pnbinom() underflows or returns NaN and
  # warns. window_logp() floors those values and the objective treats a non-finite
  # value as very large, so these warnings say nothing about the final fit.
  cdf_noise <- "underflow|NaNs produced|bratio|bgrat"
  fit <- withCallingHandlers(
    fit_window(y, X1, R, p, poisson_start(y, X1), sandwich = sandwich),
    warning = function(w) if (grepl(cdf_noise, conditionMessage(w))) invokeRestart("muffleWarning"))
  fit$terms <- delete.response(tt)
  fit$xlevels <- .getXlevels(tt, mf)
  fit$R <- R
  fit$p <- p
  fit$n <- length(y)
  class(fit) <- "range_fit"
  fit
}

# Predicted mean count exp(x'beta) for the rows of newdata
predict_range <- function(fit, newdata) {
  mf <- model.frame(fit$terms, newdata, xlev = fit$xlevels)
  fit$dists(range_design(fit$terms, mf))[[1]]$mean
}

print.range_fit <- function(x, ...) {
  label <- if (x$R == 0 && x$p == 0) "NB2" else if (x$p == 0) "fR" else if (x$R == 0) "pB" else "uRp"
  cat(sprintf("%s (R = %g, p = %g%%), n = %d, converged: %s\n", label, x$R, x$p, x$n, x$converged))
  print(coef_table(x), row.names = FALSE, digits = 4)
  invisible(x)
}
