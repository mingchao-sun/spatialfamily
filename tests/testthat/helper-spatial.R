# Helpers of the test suite.

# Example data and files: the installed package has them in its data folder; a source checkout in the data folder of the repository.
sp_data <- function(f) {
    p <- system.file("data", f, package = "spatialfamily")
    if (nzchar(p)) p else normalizePath(file.path(testthat::test_path("..", "..", "data"), f), mustWork = FALSE)
}

# The shapefile together with its .dbf, as the File option of jamovi hands them over.
sp_shp <- function(name) c(sp_data(paste0(name, ".shp")), sp_data(paste0(name, ".dbf")))

# Reference-only packages (spdep, spatialreg, splm, GWmodel, sf, fixest) may live in a separate library.
local({
    lib <- Sys.getenv("SP_REFLIB", "C:/dev/reflibs")
    if (dir.exists(lib)) .libPaths(c(lib, .libPaths()))
})

# Comparison of numbers (or of a logical against TRUE).
chk <- function(label, a, b = TRUE, tol = 1e-6) {
    testthat::expect_equal(as.numeric(a), as.numeric(b), tolerance = tol, label = label)
}

# Runs an analysis function headless with the options given (required options that are not given are NULL) and prints the results.
run_analysis <- function(fn, data, ...) {
    a <- list(...)
    fm <- formals(fn)
    for (n in setdiff(names(fm)[vapply(fm, function(z) identical(z, quote(expr = )), logical(1))], c("data", names(a)))) a[n] <- list(NULL)
    res <- do.call(fn, c(list(data = data), a))
    invisible(utils::capture.output(print(res)))
    invisible(res)
}
ok <- function(label, fn, data, ...) testthat::test_that(label, testthat::expect_no_error(run_analysis(fn, data, ...)))
err <- function(label, fn, data, ...) testthat::test_that(label, testthat::expect_error(run_analysis(fn, data, ...)))

# Columbus (49 neighbourhoods) with its contiguity weights built directly from the edge list of the data folder
# (230 links), in style "W" (row-standardised) or "B" (binary). Independent of the module's weights code.
sp_columbus <- function(style = "W") {
    d <- read.csv(sp_data("columbus.csv")); e <- read.csv(sp_data("columbus_edges.csv"))
    B <- matrix(0, nrow(d), nrow(d)); B[cbind(match(e$from, d$id), match(e$to, d$id))] <- 1
    W <- if (style == "W") B / rowSums(B) else B
    list(d = d, W = Matrix::Matrix(W, sparse = TRUE), Wd = W)
}

# Full log-likelihood of y = rho W y + X b + u, u = lambda W u + e at (rho, lambda, b, s2), with dense determinants.
sp_ref_loglik <- function(th, y, X, W, useRho, useLam) {
    n <- length(y); k <- 0; rho <- 0; lam <- 0
    if (useRho) { rho <- th[1]; k <- 1 }
    if (useLam) { lam <- th[k + 1]; k <- k + 1 }
    b <- th[k + seq_len(ncol(X))]; s2 <- th[length(th)]
    A <- diag(n) - rho * W; B <- diag(n) - lam * W
    e <- as.numeric(B %*% (A %*% y - X %*% b))
    as.numeric(determinant(A)$modulus + determinant(B)$modulus) - n / 2 * log(2 * pi * s2) - sum(e^2) / (2 * s2)
}

# Standard errors from a numerical Hessian of sp_ref_loglik with a step proportional to each parameter
# (central differences, Richardson extrapolation over two steps).
sp_ref_se <- function(th, ...) {
    f <- function(v) sp_ref_loglik(v, ...); k <- length(th)
    H <- function(h) {
        out <- matrix(0, k, k)
        for (i in 1:k) for (j in i:k) {
            ei <- replace(numeric(k), i, h[i]); ej <- replace(numeric(k), j, h[j])
            out[i, j] <- out[j, i] <- (f(th + ei + ej) - f(th + ei - ej) - f(th - ei + ej) + f(th - ei - ej)) / (4 * h[i] * h[j])
        }
        out
    }
    h <- 1e-3 * pmax(abs(th), 1e-2 * max(abs(th)))
    Hr <- (4 * H(h / 2) - H(h)) / 3
    sqrt(diag(solve(-Hr)))
}

# The notices of a headless result, as a named character vector (name = the notice's name).
sp_notices <- function(res) {
    n <- Filter(function(x) inherits(x, "Notice"), res$items)
    vapply(n, function(x) as.character(x$content), "")
}
