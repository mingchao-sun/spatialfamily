test_that("the weights analyses say when the weights depend on row order, degrees, orders or shared locations", {
  # 10 x 10 grid, 5 nearest neighbours: the number of units with a tie at the 5th distance, counted here directly from
  # the distances. Version 1.0.0 gave none of these notices.
  g <- expand.grid(x = 1:10, y = 1:10); g$id <- seq_len(nrow(g)); g$v <- sin(g$x) + cos(g$y)
  D <- as.matrix(dist(g[, c("x", "y")])); diag(D) <- Inf
  ties <- sum(apply(D, 1, function(d) { s <- sort(d); abs(s[6] - s[5]) < 1e-9 }))
  nt <- sp_notices(run_analysis(swm, g, xVar = "x", yVar = "y", wMethod = "knn", wK = 5))
  chk("ties: count", grepl(sprintf("^%d unit\\(s\\) have ties at the distance of their 5th nearest neighbour", ties), nt[[".ties"]]))
  # coordinates named like degrees with the option off; swapped with the option on
  d <- transform(g, lon = -100 + x / 10, lat = 35 + y / 10)
  chk("degree names", ".degnames" %in% names(sp_notices(run_analysis(swm, d, xVar = "lon", yVar = "lat"))))
  expect_error(run_analysis(swm, d, xVar = "lat", yVar = "lon", wLonLat = TRUE), "may be swapped")
  d2 <- transform(g, lon = 10 + x / 10, lat = 35 + y / 10)        # valid degrees either way: a warning from the names
  chk("swapped", ".swapped" %in% names(sp_notices(run_analysis(swm, d2, xVar = "lat", yVar = "lon", wLonLat = TRUE))))
  # higher orders and the order ignored with inverse distance
  chk("order 2", ".order" %in% names(sp_notices(run_analysis(swm, g, xVar = "x", yVar = "y", wK = 4, wOrder = 2))))
  chk("order ignored for inverse distance", ".orderidw" %in% names(sp_notices(run_analysis(swm, g, xVar = "x", yVar = "y", wMethod = "idw", wCutoff = 3, wOrder = 2))))
  # shared locations: units 2 and 3 at the location of unit 1
  s <- g; s$x[2:3] <- s$x[1]; s$y[2:3] <- s$y[1]
  chk("shared locations", grepl("3 unit\\(s\\) share their location", sp_notices(run_analysis(swm, s, xVar = "x", yVar = "y"))[[".ties"]]))
  set.seed(1); s$z <- s$v + rnorm(100)
  chk("GWR shared locations", ".dupgwr" %in% names(sp_notices(run_analysis(gwr, s, dep = "z", covs = "v", xVar = "x", yVar = "y", bwMethod = "manual", bw = 30))))
  s$x[2:30] <- s$x[1]; s$y[2:30] <- s$y[1]
  expect_error(run_analysis(gwr, s, dep = "z", covs = "v", xVar = "x", yVar = "y", bwMethod = "manual", bw = 30), "more than 20%")
})
