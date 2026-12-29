test_that("effects of SLX and SDEM are right for weights whose rows do not all sum to 1", {
  # Columbus edge list with binary weights (style B). For y = X b + W X theta (+ spatial error) the matrix of
  # derivatives of y with respect to x_k is I b_k + W theta_k, so (LeSage and Pace, 2009, Ch. 2.7) the average direct
  # effect is b_k + mean(diag(W)) theta_k = b_k, the average total effect b_k + mean(rowSums(W)) theta_k, and the
  # indirect effect their difference. Version 1.0.0 showed theta_k as the indirect effect (79% too small here).
  cb <- sp_columbus("B"); d <- cb$d; W <- cb$Wd; cW <- mean(rowSums(W))
  edges <- sp_data("columbus_edges.csv")
  for (m in c("slx", "sdem")) {
      res <- run_analysis(sreg, d, dep = "CRIME", covs = c("INC", "HOVAL"), idVar = "id", wSource = "adjacency", wFile = edges,
                          wStyle = "B", model = m, nsim = 0)
      et <- res$effectsTable$asDF
      X <- cbind(`(Intercept)` = 1, INC = d$INC, HOVAL = d$HOVAL)
      b <- if (m == "slx") coef(lm(d$CRIME ~ X[, 2:3] + I(W %*% X[, 2:3])))[-1] else sp_sreg(d$CRIME, X, cb$W, "sdem", 2:3, rowstd = FALSE)$beta[-1]
      ref <- cbind(direct = b[1:2] + mean(diag(W)) * b[3:4], total = b[1:2] + cW * b[3:4])
      chk(paste(m, "direct"), et$est[et$kind == "Direct"], ref[, "direct"], 1e-8)
      chk(paste(m, "indirect"), et$est[et$kind == "Indirect"], ref[, "total"] - ref[, "direct"], 1e-8)
      chk(paste(m, "total"), et$est[et$kind == "Total"], ref[, "total"], 1e-8)
  }
  # spatial panel SLX with binary weights: the same c
  pan <- read.csv(sp_data("columbus_panel.csv"))
  res <- run_analysis(span, pan, dep = "y", covs = c("x1", "x2"), timeVar = "time", idVar = "id", wSource = "adjacency", wFile = edges,
                      wStyle = "B", model = "slx", nsim = 0)
  et <- res$effectsTable$asDF; cf <- res$coef$asDF
  th <- cf$est[match(c("W:x1", "W:x2"), cf$term)]
  chk("panel slx indirect", et$est[et$kind == "Indirect"], cW * th, 1e-8)
})
