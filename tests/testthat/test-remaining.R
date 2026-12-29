test_that("the test of remaining spatial dependence is valid after each model", {
  # Columbus, CRIME on INC and HOVAL, contiguity edge list. After OLS and SLX: Moran's I of the residuals (as before).
  # After SAR and SEM: the likelihood ratio test against SAC, 2 (ll_SAC - ll), 1 df, with ll_SAC from a separate SAC fit.
  # After SDM, SDEM and SAC: no test, and a note. Version 1.0.0 showed Moran's I of y - fitted after every model, which
  # rejects in 100% of samples after a correct SEM and in 0% after a correct SAR.
  cb <- sp_columbus("W"); d <- cb$d; edges <- sp_data("columbus_edges.csv")
  X <- cbind(`(Intercept)` = 1, INC = d$INC, HOVAL = d$HOVAL); y <- d$CRIME
  run <- function(m) run_analysis(sreg, d, dep = "CRIME", covs = c("INC", "HOVAL"), idVar = "id", wSource = "adjacency", wFile = edges, model = m, nsim = 0)$moranTable
  for (m in c("ols", "slx")) {
      mt <- run(m)$asDF
      f <- sp_sreg(y, X, cb$W, m, if (m == "slx") 2:3 else NULL)
      chk(paste(m, "Moran's I of the residuals"), mt$stat, sp_moran(f$resid, cb$W, "randomisation", "two.sided")$stat, 1e-12)
  }
  sac <- sp_sreg(y, X, cb$W, "sac")$ll
  for (m in c("sar", "sem")) {
      mt <- run(m)$asDF
      lr <- 2 * (sac - sp_sreg(y, X, cb$W, m)$ll)
      chk(paste(m, "likelihood ratio against SAC"), mt$stat, lr, 1e-6)
      chk(paste(m, "p-value"), mt$p, pchisq(lr, 1, lower.tail = FALSE), 1e-6)
  }
  for (m in c("sdm", "sdem", "sac")) {
      mt <- run(m)
      chk(paste(m, "no test"), mt$rowCount == 0)
      chk(paste(m, "a note says why"), any(grepl("not a valid test", unlist(lapply(mt$notes, function(n) n$note)))))
  }
})
