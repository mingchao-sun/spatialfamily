test_that("effects of SAR, SDM and SAC are right when some units have no neighbours", {
  # Columbus contiguity with every link of units 1, 2 and 3 removed (three units without neighbours), row-standardised.
  # Reference: S = (I - rho W)^-1 by dense inversion; direct = mean(diag(S)) b + mean(diag(S W)) theta,
  # total = mean(S 1) b + mean(S W 1) theta. Version 1.0.0 used 1 / (1 - rho) for the totals whenever the style was
  # row-standardised, which is right only when every row of W sums to 1 (indirect effects about 6% too large).
  cb <- sp_columbus("B"); d <- cb$d; B <- cb$Wd; n <- nrow(d)
  B[1:3, ] <- 0; B[, 1:3] <- 0
  W <- B / pmax(rowSums(B), 1); Ws <- Matrix::Matrix(W, sparse = TRUE)
  X <- cbind(`(Intercept)` = 1, INC = d$INC, HOVAL = d$HOVAL); y <- d$CRIME
  for (m in c("sar", "sdm", "sac")) {
      lagcols <- if (m == "sdm") 2:3 else NULL
      fit <- sp_sreg(y, X, Ws, m, lagcols)
      vars <- data.frame(b = 2:3, t = if (m == "sdm") 4:5 else NA)
      ef <- sp_effects_point(fit$rho, fit$beta, vars, Ws, fit$ldeng)
      S <- solve(diag(n) - fit$rho * W); SW <- S %*% W
      th <- if (m == "sdm") fit$beta[4:5] else 0
      dir <- mean(diag(S)) * fit$beta[2:3] + mean(diag(SW)) * th
      tot <- mean(rowSums(S)) * fit$beta[2:3] + mean(rowSums(SW)) * th
      chk(paste(m, "direct"), ef[, 1], dir, 1e-10)
      chk(paste(m, "total"), ef[, 3], tot, 1e-10)
      chk(paste(m, "indirect"), ef[, 2], tot - dir, 1e-10)
  }
  # the spatial panel analysis uses the same effects: pooled SAR on Columbus over 3 periods with the same weights
  set.seed(3); T <- 3; xx <- rnorm(n * T); yy <- as.numeric(kronecker(diag(T), solve(diag(n) - 0.5 * W)) %*% (1 + xx + rnorm(n * T)))
  pf <- sp_panel_fit(yy, cbind(x = xx), Ws, n, T, "sar", "individual")
  ef <- sp_effects_point(pf$rho, pf$beta, data.frame(b = 1, t = NA), Ws, pf$ldeng)
  S <- solve(diag(n) - pf$rho * W)
  chk("panel total", ef[1, 3], mean(rowSums(S)) * pf$beta[1], 1e-10)
})
