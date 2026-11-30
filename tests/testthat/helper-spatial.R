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
