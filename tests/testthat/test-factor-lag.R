test_that("a factor among the lagged covariates gets a spatial lag of each dummy", {
  # Columbus with a three-level factor (distance to the centre in thirds) in the first box. SLX coefficients equal lm() on
  # INC, the two dummies and the spatial lags of all three; the SDM has three lag terms. Version 1.0.0 lagged INC only and
  # did not say so.
  cb <- sp_columbus("W"); d <- cb$d; edges <- sp_data("columbus_edges.csv")
  d$zone <- cut(d$DISCBD, quantile(d$DISCBD, 0:3 / 3), include.lowest = TRUE, labels = c("near", "mid", "far"))
  run <- function(m) run_analysis(sreg, d, dep = "CRIME", covs = c("INC", "zone"), idVar = "id", wSource = "adjacency", wFile = edges, model = m, nsim = 0)
  cf <- run("slx")$coef$asDF
  D <- cbind(INC = d$INC, mid = d$zone == "mid", far = d$zone == "far") * 1
  ref <- coef(lm(d$CRIME ~ D + I(cb$Wd %*% D)))
  chk("slx coefficients equal lm with lagged dummies", cf$est[match(c("(Intercept)", "INC", "zone (mid)", "zone (far)", "W:INC", "W:zone (mid)", "W:zone (far)"), cf$term)], ref, 1e-8)
  cf <- run("sdm")$coef$asDF
  chk("sdm has a lag of each dummy", sum(grepl("^W:", cf$term)) == 3)
})
