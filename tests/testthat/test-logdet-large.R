test_that("above 1500 units the log-determinant, the estimates and the traces are exact", {
  # A 40 x 40 grid (1600 units), rook contiguity. The exact maximum likelihood estimate is found here by optimize() with
  # Matrix::determinant at every step; the traces of G = W (I - rho W)^-1 come from the dense eigenvalues of W.
  # Version 1.0.0 used an 81-point spline of the log-determinant (rho about 0.2 SE away at rho = 0.95), stochastic
  # traces (direct effect off by about 2%), and refused weights that are not row-standardised.
  g <- expand.grid(i = 1:40, j = 1:40); n <- nrow(g)
  D <- as.matrix(dist(g)); B <- (abs(D - 1) < 1e-9) * 1
  for (style in c("W", "B")) {
      W <- if (style == "W") B / rowSums(B) else B
      Ws <- Matrix::Matrix(W, sparse = TRUE)
      ev <- eigen(W, only.values = TRUE)$values; ev <- Re(ev)
      set.seed(11); x <- rnorm(n)
      rho0 <- if (style == "W") 0.95 else 0.23
      y <- as.numeric(solve(diag(n) - rho0 * W, 1 + 2 * x + rnorm(n)))
      X <- cbind(`(Intercept)` = 1, x = x)
      fit <- sp_sreg(y, X, Ws, "sar", rowstd = style == "W", diag = FALSE)
      I <- Matrix::Diagonal(n)
      conc <- function(r) { e <- lm.fit(X, y - r * as.numeric(Ws %*% y))$residuals
                            as.numeric(Matrix::determinant(I - r * Ws)$modulus) - n / 2 * (log(2 * pi * sum(e^2) / n) + 1) }
      ref <- optimize(conc, c(-0.99, 0.999) / max(abs(ev)), maximum = TRUE, tol = 1e-10)
      chk(paste(style, "rho equals the exact maximum"), fit$rho, ref$maximum, 1e-6)
      chk(paste(style, "log-likelihood equals the exact maximum"), fit$ll, ref$objective, 1e-9)
      le <- fit$ldeng
      for (r in c(c(-0.5, 0.3) / max(abs(ev)), fit$rho)) {
          chk(sprintf("%s tr(G) at %.3f", style, r), le$tr1(r), sum(ev / (1 - r * ev)), 1e-8)
          chk(sprintf("%s tr(G^2) at %.3f", style, r), -le$d2ld(r), sum(ev^2 / (1 - r * ev)^2), 1e-7)
      }
      ef <- sp_effects_point(fit$rho, fit$beta, data.frame(b = 2, t = NA), Ws, le)
      chk(paste(style, "direct effect"), ef[1, 1], fit$beta[2] * mean(1 / (1 - fit$rho * ev)), 1e-9)
  }
  # dense weights above 1500 units are refused with a message
  Wd <- Matrix::Matrix(1 / (D + diag(n)) - diag(n), sparse = TRUE)
  expect_error(sp_logdet_engine(Wd, FALSE), "dense")
})

test_that("above 1500 units the maximum likelihood notice names the exact method, in English, Japanese and Chinese", {
  # Version 1.0.1 said "a sparse LU grid with a spline", in Japanese and Chinese too (the last check looks for "spline").
  set.seed(5); n <- 1600
  big <- data.frame(x = stats::runif(n), y = stats::runif(n), a = stats::rnorm(n)); big$z <- 1 + big$a + stats::rnorm(n)
  ml <- function() {
      r <- run_analysis(sreg, big, dep = "z", covs = "a", xVar = "x", yVar = "y", model = "sar", effects = FALSE, moranRes = FALSE)
      as.character(Filter(function(x) inherits(x, "Notice") && identical(x$name, ".ml"), r$items)[[1]]$content)
  }
  old <- Sys.getenv("LANGUAGE"); on.exit(Sys.setenv(LANGUAGE = old), add = TRUE)
  Sys.setenv(LANGUAGE = "en")
  testthat::expect_identical(ml(), paste("Maximum likelihood; the log-determinant is computed exactly by a sparse LU decomposition at every evaluation.",
                                         "Standard errors are from the analytic observed information matrix of the full log-likelihood."))
  for (lang in c("ja", "zh_Hans")) {
      Sys.setenv(LANGUAGE = lang); m <- ml()
      chk(paste(lang, "translated"), !grepl("sparse LU", m, fixed = TRUE))
      chk(paste(lang, "no spline"), !grepl(if (lang == "ja") "\u30b9\u30d7\u30e9\u30a4\u30f3" else "\u6837\u6761", m, fixed = TRUE))
  }
})
