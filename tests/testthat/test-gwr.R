test_that("geographically weighted regression agrees with GWmodel", {
  skip_if_not_installed("GWmodel")
  skip_if_not_installed("sp")
  # GWR engine against GWmodel (reference-only package in C:/dev/reflibs; run in the full local R).
  suppressMessages({library(GWmodel); library(sp)})
  col <- read.csv(sp_data("columbus.csv")); xy <- cbind(col$X, col$Y)
  sdf <- SpatialPointsDataFrame(xy, col)
  y <- col$CRIME; X <- cbind(1, col$INC, col$HOVAL)
  for (kern in c("bisquare", "gaussian", "exponential", "tricube", "boxcar")) {
      for (ad in c(TRUE, FALSE)) {
          bw <- if (ad) 25 else 6
          ref <- suppressWarnings(gwr.basic(CRIME ~ INC + HOVAL, data = sdf, bw = bw, kernel = kern, adaptive = ad))
          fit <- sp_gwr(y, X, xy, FALSE, kern, ad, bw)
          lab <- sprintf("%s %s", kern, if (ad) "adaptive" else "fixed")
          chk(paste(lab, "coefficients"), fit$beta, as.matrix(ref$SDF@data[, c("Intercept", "INC", "HOVAL")]), 1e-6)
          chk(paste(lab, "standard errors"), fit$se, as.matrix(ref$SDF@data[, c("Intercept_SE", "INC_SE", "HOVAL_SE")]), 1e-6)
          chk(paste(lab, "AICc"), fit$aicc, ref$GW.diagnostic$AICc, 1e-8)
          chk(paste(lab, "R2"), fit$r2, ref$GW.diagnostic$gw.R2, 1e-8)
      }
  }
  ref <- suppressWarnings(gwr.basic(CRIME ~ INC + HOVAL, data = sdf, bw = 25, adaptive = TRUE))
  fit <- sp_gwr(y, X, xy, FALSE, "bisquare", TRUE, 25)
  chk("effective number of parameters", fit$enp, ref$GW.diagnostic$enp, 1e-8)
  # bandwidth selection: AICc at the selected bandwidth must be no worse than GWmodel's
  bwr <- suppressWarnings(bw.gwr(CRIME ~ INC + HOVAL, data = sdf, approach = "AICc", kernel = "bisquare", adaptive = TRUE))
  sel <- sp_gwr(y, X, xy, FALSE, "bisquare", TRUE, NULL)
  ra <- suppressWarnings(gwr.basic(CRIME ~ INC + HOVAL, data = sdf, bw = bwr, kernel = "bisquare", adaptive = TRUE))$GW.diagnostic$AICc
  cat(sprintf("   bandwidth: mine %g (AICc %.4f), GWmodel %g (AICc %.4f)\n", sel$bw, sel$aicc, bwr, ra))
  chk("selected bandwidth has AICc <= GWmodel's", sel$aicc <= ra + 1e-8, TRUE)
  # lon/lat distances
  nc <- read.csv(sp_data("nc_sids.csv")); ll <- cbind(nc$lon, nc$lat)
  sdl <- SpatialPointsDataFrame(ll, nc, proj4string = CRS("+proj=longlat +datum=WGS84"))
  ref <- suppressWarnings(gwr.basic(sids_rate74 ~ nonwhite_share74, data = sdl, bw = 30, kernel = "bisquare", adaptive = TRUE, longlat = TRUE))
  fit <- sp_gwr(nc$sids_rate74, cbind(1, nc$nonwhite_share74), ll, TRUE, "bisquare", TRUE, 30)
  chk("great-circle distances: coefficients", fit$beta, as.matrix(ref$SDF@data[, c("Intercept", "nonwhite_share74")]), 5e-3)   # GWmodel computes great-circle distances slightly differently
})
