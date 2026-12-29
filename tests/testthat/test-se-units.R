test_that("maximum likelihood standard errors do not depend on the units of the variables", {
  # Columbus, CRIME on INC and HOVAL, contiguity weights. Standard errors of every ML model equal those of a numerical
  # Hessian with steps proportional to each parameter; with CRIME in other units (x 1e4: residual SD near 1e5, as
  # prices in dollars; x 1e-3: residual SD near 0.01) the standard errors of b and sigma scale with the units and those
  # of rho and lambda do not change. Version 1.0.0 gave missing standard errors at x 1e4 and wrong ones at x 1e-3.
  cb <- sp_columbus("W"); d <- cb$d
  X <- cbind(`(Intercept)` = 1, INC = d$INC, HOVAL = d$HOVAL)
  for (m in c("sar", "sem", "sac", "sdm", "sdem")) {
      lagcols <- if (m %in% c("sdm", "sdem")) 2:3 else NULL
      f1 <- sp_sreg(d$CRIME, X, cb$W, m, lagcols)
      chk(paste(m, "covariance computed"), isTRUE(f1$vcov_ok))
      useRho <- m %in% c("sar", "sdm", "sac"); useLam <- m %in% c("sem", "sdem", "sac")
      Xf <- if (is.null(lagcols)) X else cbind(X, as.matrix(cb$Wd %*% X[, lagcols]))
      th <- c(if (useRho) f1$rho, if (useLam) f1$lambda, f1$beta, f1$s2)
      ref <- sp_ref_se(th, y = d$CRIME, X = Xf, W = cb$Wd, useRho = useRho, useLam = useLam)
      se1 <- sqrt(diag(f1$vcov))
      chk(paste(m, "standard errors equal a numerical Hessian with scaled steps"), se1 / ref, rep(1, length(ref)), 1e-5)
      for (u in c(1e4, 1e-3)) {
          fu <- sp_sreg(d$CRIME * u, X, cb$W, m, lagcols)
          chk(sprintf("%s x %g: covariance computed", m, u), isTRUE(fu$vcov_ok))
          sc <- c(rep(1, useRho + useLam), rep(u, ncol(Xf)), u^2)
          chk(sprintf("%s x %g: standard errors scale with the units", m, u), sqrt(diag(fu$vcov)) / (se1 * sc), rep(1, length(se1)), 1e-6)
      }
  }
})

test_that("OLS and SLX standard errors with a covariate in very large units", {
  cb <- sp_columbus("W"); d <- cb$d
  X <- cbind(`(Intercept)` = 1, INC = d$INC * 1e8, HOVAL = d$HOVAL)
  for (m in c("ols", "slx")) {
      f <- sp_sreg(d$CRIME, X, cb$W, m, if (m == "slx") 2:3 else NULL)
      Xf <- if (m == "ols") X else cbind(X, as.matrix(cb$Wd %*% X[, 2:3]))
      ref <- summary(stats::lm(d$CRIME ~ Xf - 1))$coefficients[, 2]
      chk(paste(m, "standard errors equal lm"), f$coef$se / ref, rep(1, length(ref)), 1e-8)
  }
})
