test_that("standard errors, limits and p-values of the effects do not depend on the units or the seed", {
  # Columbus, CRIME on INC and HOVAL, contiguity weights. Reference standard errors: the delta method with a numerical
  # Jacobian of the effects (dense inverse of I - rho W) and the model's covariance matrix. Version 1.0.0 gave the standard
  # deviation of 500 simulated effects drawn with the eigenvectors of the covariance: too large, heavy-tailed, and
  # dependent on the seed and on the units of the variables.
  cb <- sp_columbus("W"); d <- cb$d; W <- cb$Wd; n <- nrow(d)
  edges <- sp_data("columbus_edges.csv")
  X <- cbind(`(Intercept)` = 1, INC = d$INC, HOVAL = d$HOVAL)
  for (m in c("sar", "sdm", "sac")) {
      run <- function(u = 1, seed = 1, nsim = 10000)
          run_analysis(sreg, transform(d, CRIME = CRIME * u), dep = "CRIME", covs = c("INC", "HOVAL"), idVar = "id", wSource = "adjacency",
                       wFile = edges, model = m, nsim = nsim, seed = seed)$effectsTable$asDF
      e1 <- run()
      fit <- sp_sreg(d$CRIME, X, cb$W, m, if (m == "sdm") 2:3 else NULL)
      nm <- c("rho", fit$pnames); V <- fit$vcov[nm, nm]
      eff <- function(th) {
          S <- solve(diag(n) - th[1] * W); b <- th[-1]
          tt <- if (m == "sdm") b[4:5] else c(0, 0)
          dir <- mean(diag(S)) * b[2:3] + mean(diag(S %*% W)) * tt
          tot <- mean(rowSums(S)) * b[2:3] + mean(rowSums(S %*% W)) * tt
          c(rbind(dir, tot - dir, tot))
      }
      th <- c(fit$rho, fit$beta); J <- matrix(0, 6, length(th))
      for (j in seq_along(th)) { h <- 1e-5 * max(abs(th[j]), 1); J[, j] <- (eff(replace(th, j, th[j] + h)) - eff(replace(th, j, th[j] - h))) / (2 * h) }
      chk(paste(m, "estimates"), e1$est, eff(th), 1e-8)
      chk(paste(m, "delta-method standard errors"), e1$se, sqrt(diag(J %*% V %*% t(J))), 1e-6)
      chk(paste(m, "z"), e1$z, e1$est / e1$se, 1e-12)
      chk(paste(m, "limits bracket the estimate"), all(e1$lo < e1$est & e1$est < e1$hi))
      e2 <- run(u = 1000)
      chk(paste(m, "x 1000: estimates and SE scale"), c(e2$est, e2$se, e2$lo, e2$hi) / c(e1$est, e1$se, e1$lo, e1$hi), rep(1000, 24), 1e-6)
      chk(paste(m, "x 1000: p unchanged"), e2$p, e1$p, 1e-12)
      e3 <- run(seed = 7)
      chk(paste(m, "seed: standard errors unchanged"), e3$se, e1$se, 1e-12)
      chk(paste(m, "seed: p within simulation error"), max(abs(e3$p - e1$p)) < 0.02)
      e0 <- run(nsim = 0)
      chk(paste(m, "no simulations: normal limits"), e0$hi, e0$est + qnorm(0.975) * e0$se, 1e-10)
  }
  # spatial panel SAR (unit fixed effects): the same delta method on the N x N weights
  pan <- read.csv(sp_data("columbus_panel.csv"))
  res <- run_analysis(span, pan, dep = "y", covs = c("x1", "x2"), timeVar = "time", idVar = "id", wSource = "adjacency", wFile = edges, model = "sar", nsim = 0)
  et <- res$effectsTable$asDF; cf <- res$coef$asDF
  chk("panel sar: limits from the delta method", et$lo, et$est - qnorm(0.975) * et$se, 1e-10)
  res2 <- run_analysis(span, transform(pan, y = y * 1000), dep = "y", covs = c("x1", "x2"), timeVar = "time", idVar = "id", wSource = "adjacency", wFile = edges, model = "sar")
  et2 <- res2$effectsTable$asDF; et1 <- run_analysis(span, pan, dep = "y", covs = c("x1", "x2"), timeVar = "time", idVar = "id", wSource = "adjacency", wFile = edges, model = "sar")$effectsTable$asDF
  chk("panel sar x 1000: SE scale", et2$se / et1$se, rep(1000, 6), 1e-6)
  chk("panel sar x 1000: p unchanged", et2$p, et1$p, 1e-12)
})
