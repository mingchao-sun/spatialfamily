test_that("the likelihood ratio test against OLS of SDM and SDEM is against OLS", {
  # Columbus, CRIME on INC and HOVAL, both lagged, contiguity edge list. Against OLS: 2 (ll - ll of OLS on INC and HOVAL)
  # with 1 + 2 df; against SLX: 2 (ll - ll of OLS on INC, HOVAL and their lags) with 1 df, ll by lm(). Version 1.0.0
  # labelled the test against SLX "against OLS (1 df)" (on Columbus SDM: 4.16, p = 0.041, instead of 10.72 on 3 df).
  cb <- sp_columbus("W"); d <- cb$d; edges <- sp_data("columbus_edges.csv")
  X <- cbind(INC = d$INC, HOVAL = d$HOVAL); WX <- as.matrix(cb$Wd %*% X)
  ll_ols <- as.numeric(logLik(lm(d$CRIME ~ X))); ll_slx <- as.numeric(logLik(lm(d$CRIME ~ X + WX)))
  for (m in c("sdm", "sdem", "sar")) {
      ft <- run_analysis(sreg, d, dep = "CRIME", covs = c("INC", "HOVAL"), idVar = "id", wSource = "adjacency", wFile = edges, model = m, nsim = 0)$fit$asDF
      ll <- ft$value[ft$item == "Log-likelihood"]
      lr <- ft[grepl("against OLS", ft$item), ]
      df <- if (m == "sar") 1 else 3
      chk(paste(m, "statistic against OLS"), lr$value, 2 * (ll - ll_ols), 1e-8)
      chk(paste(m, "df against OLS in the label"), grepl(sprintf("%d df", df), lr$item))
      chk(paste(m, "p against OLS"), lr$p, pchisq(2 * (ll - ll_ols), df, lower.tail = FALSE), 1e-8)
      if (m != "sar") {
          sl <- ft[grepl("against SLX", ft$item), ]
          chk(paste(m, "statistic against SLX"), sl$value, 2 * (ll - ll_slx), 1e-8)
          chk(paste(m, "p against SLX"), sl$p, pchisq(2 * (ll - ll_slx), 1, lower.tail = FALSE), 1e-8)
      }
  }
})

test_that("the spatial panel SDM and SDEM say that their likelihood ratio test is against SLX", {
  pan <- read.csv(sp_data("columbus_panel.csv"))
  for (m in c("sdm", "sdem")) {
      ft <- run_analysis(span, pan, dep = "y", covs = c("x1", "x2"), timeVar = "time", idVar = "id", wSource = "adjacency",
                         wFile = sp_data("columbus_edges.csv"), model = m, nsim = 0)$fit$asDF
      chk(paste("panel", m, "label"), any(grepl("against the panel SLX model", ft$item)))
  }
})
