# =============================================================================
# Example: fitting the range estimators
# =============================================================================
# Simulates counts from an NB2 model, adds counting error of +-20, and fits NB2
# and the three range estimators. Run from the repository root:
#   Rscript examples/fit_example.R
# =============================================================================

source("R/estimators.R")
source("R/inference.R")
source("R/fit_range.R")

set.seed(1)
simulate <- function(n) {
  d <- data.frame(x1 = rnorm(n), x2 = rbinom(n, 1, 0.4))
  d$mu <- exp(3.5 + 1.2 * d$x1 + 0.5 * d$x2)
  y_true <- rnbinom(n, size = 1 / 0.5, mu = d$mu)
  d$y <- pmax(0, y_true + sample(-20:20, n, replace = TRUE))  # recorded count
  d
}
train <- simulate(2000)
test <- simulate(5000)

fits <- list(
  NB2      = fit_range(y ~ x1 + x2, train),                 # R = p = 0
  fR20     = fit_range(y ~ x1 + x2, train, R = 20),         # fixed window +-20
  pB20     = fit_range(y ~ x1 + x2, train, p = 20),         # window +-20% of y
  uRp20_20 = fit_range(y ~ x1 + x2, train, R = 20, p = 20)  # the wider of the two
)
for (nm in names(fits)) {
  cat("\n")
  print(fits[[nm]])
}

# R = p = 0 is the NB2 maximum likelihood estimator
m <- MASS::glm.nb(y ~ x1 + x2, data = train)
cat(sprintf("\nNB2 vs MASS::glm.nb, max |difference| in beta: %.1e\n",
            max(abs(fits$NB2$beta - coef(m)))))

# Out-of-sample error against the observed count and against the true mean
cat("\nTest sample (n = 5,000)\n")
res <- t(sapply(fits, function(f) {
  pred <- predict_range(f, test)
  c(rmse = sqrt(mean((test$y - pred)^2)), rmse_true_mean = sqrt(mean((test$mu - pred)^2)))
}))
print(round(res, 2))
