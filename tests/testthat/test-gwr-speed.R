# GWR: (1) the faster passes give the same coefficients, hat values, AICc and CV as a plain computation for every kernel;
# (2) the bandwidth search adds a 10-point grid to the golden-section search of version 1.0.0 and keeps the better
# result, so the criterion is never higher, and on Columbus it reaches the lowest criterion over every adaptive
# bandwidth where the search alone stops at a local minimum; (3) the default fit at 2,000 units takes less than
# two thirds of version 1.0.0's 13 s on the same computer; (4) covariates in very large units do not fail.

col <- read.csv(sp_data("columbus.csv"))
X <- cbind(1, col$INC, col$HOVAL); y <- col$CRIME; D <- as.matrix(stats::dist(cbind(col$X, col$Y))); n <- nrow(X)
kern <- function(d, b, k) switch(k, gaussian = exp(-0.5 * (d / b)^2), exponential = exp(-d / b), bisquare = (d < b) * (1 - (d / b)^2)^2,
                                 tricube = (d < b) * (1 - (d / b)^3)^3, boxcar = (d <= b) * 1)
ref_pass <- function(bw, adaptive, k, cv = FALSE) {
    beta <- matrix(0, n, 3); sii <- numeric(n); yh <- numeric(n); cvs <- 0
    for (i in 1:n) {
        b <- if (adaptive) sort(D[i, ])[round(bw)] else bw
        w <- kern(D[i, ], b, k); if (cv) w[i] <- 0
        A <- crossprod(X * w, X); bi <- solve(A, crossprod(X * w, y))
        beta[i, ] <- bi; yh[i] <- sum(X[i, ] * bi); sii[i] <- w[i] * sum(X[i, ] * solve(A, X[i, ])); cvs <- cvs + (y[i] - yh[i])^2
    }
    trS <- sum(sii); rss <- sum((y - yh)^2)
    list(beta = beta, sii = sii, aicc = 2 * n * log(sqrt(rss / n)) + n * log(2 * pi) + n * (n + trS) / (n - 2 - trS), cv = cvs)
}

test_that("every kernel, adaptive and fixed: coefficients, hat values, AICc and CV equal a plain computation", {
    for (k in c("bisquare", "tricube", "boxcar", "gaussian", "exponential")) for (ad in c(TRUE, FALSE)) {
        bw <- if (ad) 15 else 9
        r <- sp_gwr_pass(y, X, D, bw, ad, k); ref <- ref_pass(bw, ad, k)
        chk(paste(k, ad, "coefficients"), r$beta, ref$beta, 1e-8)
        chk(paste(k, ad, "hat values"), r$sii, ref$sii, 1e-8)
        chk(paste(k, ad, "AICc"), sp_gwr_aicc(y, r$yhat, sum(r$sii)), ref$aicc, 1e-10)
        chk(paste(k, ad, "CV score"), sp_gwr_cv(y, X, D, bw, ad, k), ref_pass(bw, ad, k, cv = TRUE)$cv, 1e-8)
    }
})

test_that("the default fit at n = 2,000 takes under 8.6 s (1.5 times as fast as version 1.0.0's 12.97 s on the same computer)", {
    # a limit measured on one computer; set SP_SKIP_TIMING to skip it on a slower one
    skip_if(nzchar(Sys.getenv("SP_SKIP_TIMING")), "timing tests skipped")
    set.seed(2000); d <- data.frame(X = stats::runif(2000), Y = stats::runif(2000), x1 = stats::rnorm(2000), x2 = stats::rnorm(2000))
    d$y <- 1 + d$x1 * (1 + d$X) - 0.5 * d$x2 + stats::rnorm(2000)
    t <- system.time(run_analysis(gwr, d, dep = "y", covs = c("x1", "x2"), xVar = "X", yVar = "Y"))[["elapsed"]]
    chk(sprintf("elapsed %.2f s", t), t < 12.97 / 1.5)
})

crit_plain <- function(bw, k, cv) {
    sii <- numeric(n); yh <- numeric(n); cvs <- 0
    for (i in 1:n) {
        w <- kern(D[i, ], sort(D[i, ])[bw], k); if (cv) w[i] <- 0
        A <- crossprod(X * w, X); bi <- solve(A, crossprod(X * w, y))
        yh[i] <- sum(X[i, ] * bi); sii[i] <- w[i] * sum(X[i, ] * solve(A, X[i, ])); cvs <- cvs + (y[i] - yh[i])^2
    }
    if (cv) return(cvs)
    trS <- sum(sii); rss <- sum((y - yh)^2)
    2 * n * log(sqrt(rss / n)) + n * log(2 * pi) + n * (n + trS) / (n - 2 - trS)
}

test_that("Columbus, adaptive: the lowest criterion over every bandwidth, which the search alone misses", {
    for (cs in list(c("bisquare", "cv"), c("tricube", "aicc"), c("tricube", "cv"), c("gaussian", "aicc"), c("gaussian", "cv"))) {
        s <- vapply(5:49, crit_plain, 0, k = cs[1], cv = cs[2] == "cv")
        sel <- sp_gwr_select(y, X, D, TRUE, cs[1], cs[2])
        chk(paste(cs, collapse = " "), sel$bw, (5:49)[which.min(s)], 0)
        chk(paste(cs, collapse = " "), sel$score, min(s), 1e-10)
        chk(paste(cs, collapse = " ", "the search alone misses it"), sel$search_score > min(s) * (1 + 1e-6))
    }
})

test_that("never a higher criterion than the search alone; a tie keeps its bandwidth", {
    for (k in c("bisquare", "tricube", "boxcar", "gaussian", "exponential")) for (ad in c(TRUE, FALSE)) for (cr in c("aicc", "cv")) {
        sel <- sp_gwr_select(y, X, D, ad, k, cr)
        chk(paste(k, ad, cr, "not higher"), sel$score <= sel$search_score)
        if (sel$score >= sel$search_score * (1 - 1e-9)) chk(paste(k, ad, cr, "tie: the search's bandwidth"), sel$bw, sel$search_bw, 0)
    }
})

test_that("no bandwidth is computed twice", {
    for (ad in c(TRUE, FALSE)) for (cr in c("aicc", "cv")) {
        seen <- numeric(0); ns <- environment(sp_gwr_select); e <- new.env(parent = ns)
        e$sp_gwr_pass <- function(y, X, D, bw, ...) { seen <<- c(seen, bw); ns$sp_gwr_pass(y, X, D, bw, ...) }
        e$sp_gwr_cv <- function(y, X, D, bw, ...) { seen <<- c(seen, bw); ns$sp_gwr_cv(y, X, D, bw, ...) }
        f <- sp_gwr_select; environment(f) <- e
        sel <- f(y, X, D, ad, "bisquare", cr)
        eff <- if (ad) round(seen) else seen                         # an adaptive bandwidth is used as round(bw) neighbours
        chk(paste(ad, cr, "each bandwidth once"), !anyDuplicated(eff))
        chk(paste(ad, cr, "evaluations counted"), sel$evaluations, length(seen), 0)
    }
})

crit_plain_any <- function(bw, ad) {
    if (ad) return(crit_plain(bw, "bisquare", FALSE))
    sii <- numeric(n); yh <- numeric(n)
    for (i in 1:n) { w <- kern(D[i, ], bw, "bisquare"); A <- crossprod(X * w, X); bi <- solve(A, crossprod(X * w, y)); yh[i] <- sum(X[i, ] * bi); sii[i] <- w[i] * sum(X[i, ] * solve(A, X[i, ])) }
    trS <- sum(sii); rss <- sum((y - yh)^2); 2 * n * log(sqrt(rss / n)) + n * log(2 * pi) + n * (n + trS) / (n - 2 - trS)
}

test_that("a bandwidth set by hand: no search, the same fit", {
    xy <- cbind(col$X, col$Y)
    for (ad in c(TRUE, FALSE)) {
        bw <- if (ad) 20 else 9
        f <- sp_gwr(y, X, xy, FALSE, "bisquare", ad, bw, "aicc")
        chk("no selection", is.null(f$selection)); chk("bandwidth", f$bw, bw, 0)
        chk("AICc", f$aicc, crit_plain_any(bw, ad), 1e-10)
    }
})

test_that("covariates in very large units: the same t values", {
    xy <- cbind(col$X, col$Y)
    f1 <- sp_gwr(y, X, xy, FALSE, "bisquare", TRUE, 20, "aicc")
    f2 <- sp_gwr(y, cbind(1, col$INC * 1e8, col$HOVAL), xy, FALSE, "bisquare", TRUE, 20, "aicc")
    chk("t values", f2$tval, f1$tval, 1e-8)
})
