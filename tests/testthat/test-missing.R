test_that("missing values: drop the rows (the default, as before) or stop the analysis", {
  # Columbus with CRIME missing in rows 1 to 3. Default: the results equal those of the same analysis on the 46 complete
  # rows, as in version 1.0.0, and the notice says that dropping units changes which units are neighbours. With
  # "Stop the analysis" every one of the five analyses stops with the number of rows and the variable.
  d <- read.csv(sp_data("columbus.csv")); dm <- d; dm$CRIME[1:3] <- NA; d46 <- d[-(1:3), ]
  calls <- list(
      swm = list(swm, list(xVar = "X", yVar = "Y", idVar = "id"), function(r) r$summary$asDF),
      moran = list(moran, list(vars = "CRIME", xVar = "X", yVar = "Y"), function(r) r$global$asDF),
      lisa = list(lisa, list(var = "CRIME", xVar = "X", yVar = "Y", nperm = 99), function(r) r$counts$asDF),
      sreg = list(sreg, list(dep = "CRIME", covs = c("INC", "HOVAL"), xVar = "X", yVar = "Y", nsim = 0), function(r) r$coef$asDF),
      gwr = list(gwr, list(dep = "CRIME", covs = c("INC", "HOVAL"), xVar = "X", yVar = "Y", bwMethod = "manual", bw = 30), function(r) r$summary$asDF))
  for (a in names(calls)) {
      cl <- calls[[a]]
      if (a == "swm") { dm$X[1:3] <- NA }               # the weights analysis uses only the coordinates and the id
      r1 <- do.call(run_analysis, c(list(cl[[1]], dm), cl[[2]]))
      r2 <- do.call(run_analysis, c(list(cl[[1]], d46), cl[[2]]))
      chk(paste(a, "default: same results as on the complete rows"), identical(cl[[3]](r1), cl[[3]](r2)))
      chk(paste(a, "default: the notice says that neighbours change"), any(grepl("changes which units are neighbours", sp_notices(r1))))
      expect_error(do.call(run_analysis, c(list(cl[[1]], dm, missing = "stop"), cl[[2]])), "3 row\\(s\\) have missing values in", label = paste(a, "stop"))
      if (a == "swm") dm$X <- d$X
  }
})
