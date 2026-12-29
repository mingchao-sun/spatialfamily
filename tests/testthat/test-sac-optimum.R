test_that("the spatial lag + error model reaches the maximum of the likelihood", {
  # Columbus, CRIME on INC and HOVAL, contiguity weights, row-standardised and binary. The reference maximum is found
  # here from the profile: for each lambda the best rho by optimize(), then the best lambda by optimize(), with dense
  # determinants. Version 1.0.0 stopped its L-BFGS-B search early, up to 2.4e-3 (relative) from the maximum.
  for (style in c("W", "B")) {
      cb <- sp_columbus(style); d <- cb$d; W <- cb$Wd; n <- nrow(d)
      X <- cbind(`(Intercept)` = 1, INC = d$INC, HOVAL = d$HOVAL); y <- d$CRIME
      fit <- sp_sreg(y, X, cb$W, "sac", rowstd = style == "W")
      ev <- Re(eigen(W, only.values = TRUE)$values); lo <- 1 / min(ev); hi <- 1 / max(ev)
      conc <- function(r, l) {
          A <- diag(n) - r * W; B <- diag(n) - l * W
          e <- lm.fit(B %*% X, as.numeric(B %*% A %*% y))$residuals
          as.numeric(determinant(A)$modulus + determinant(B)$modulus) - n / 2 * (log(2 * pi * sum(e^2) / n) + 1)
      }
      prof <- function(l) optimize(function(r) conc(r, l), c(lo, hi) * 0.9999, maximum = TRUE, tol = 1e-12)
      lam <- optimize(function(l) prof(l)$objective, c(lo, hi) * 0.9999, maximum = TRUE, tol = 1e-12)$maximum
      rho <- prof(lam)$maximum
      chk(paste(style, "rho and lambda at the maximum"), c(fit$rho, fit$lambda), c(rho, lam), 1e-7)
      chk(paste(style, "log-likelihood at the maximum"), fit$ll, conc(rho, lam), 1e-12)
  }
})
