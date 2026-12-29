# Tables of all units show at most 400 units (jamovi needed about 2.5 minutes for 2,000 rows), with a note; every other
# result uses all units. GWR can save its local coefficients and t values, one column per term, so the values of every
# unit stay available.
sp_t_sample <- function(n, seed) {
    set.seed(seed); d <- data.frame(cx = stats::runif(n), cy = stats::runif(n), x1 = stats::rnorm(n), x2 = stats::rnorm(n))
    d$y <- 1 + d$x1 * (1 + d$cx) - 0.5 * d$x2 + stats::rnorm(n); d
}
lim <- 400L

test_that("Local: the table of all units stops at 400 units, with a note; the counts use all units", {
    n <- lim + 20L; d <- sp_t_sample(n, 7101)
    r <- run_analysis(lisa, d, var = "y", xVar = "cx", yVar = "cy", wMethod = "knn", wK = 6, nperm = 99, showUnits = TRUE)
    u <- r$units$asDF
    expect_equal(nrow(u), lim)
    expect_equal(u$x, d$y[seq_len(lim)])
    expect_match(r$units$notes$limit$note, "first 400 of the 420 units, in data order", fixed = TRUE)
    expect_equal(sum(r$counts$asDF$n), n)
    s <- run_analysis(lisa, d[seq_len(lim), ], var = "y", xVar = "cx", yVar = "cy", wMethod = "knn", wK = 6, nperm = 99, showUnits = TRUE)
    expect_null(s$units$notes$limit)
})

test_that("GWR: the table of local estimates stops at 400 units, with a note", {
    d <- sp_t_sample(lim + 20L, 7102)
    r <- run_analysis(gwr, d, dep = "y", covs = c("x1", "x2"), xVar = "cx", yVar = "cy", bwMethod = "manual", bw = 40, showLocal = TRUE, maps = FALSE)
    expect_equal(nrow(r$local$asDF), lim)
    expect_match(r$local$notes$limit$note, "first 400 of the 420 units", fixed = TRUE)
})

gwr_saved <- function(data, ...) {
    opts <- gwrOptions$new(...)
    for (o in c("saveCoef", "saveT")) opts$.__enclos_env__$private[[paste0("..", o)]]$.__enclos_env__$private$.value <- list(value = TRUE, vars = list(), synced = list())
    an <- gwrClass$new(options = opts, data = data); an$init(); an$run()
    get_out <- function(nm) {
        p <- an$results[[nm]]$.__enclos_env__$private
        list(keys = unlist(p$.keys), titles = p$.titles, rows = as.integer(p$.rowNums), values = p$.values)
    }
    list(coef = get_out("saveCoef"), t = get_out("saveT"), local = an$results$local$asDF)
}

test_that("GWR saves one column of local coefficients and one of t values per term, in the rows used", {
    d <- utils::read.csv(sp_data("columbus.csv"))
    f <- d[-c(3, 10:14, 40), ]                                    # a filter: jamovi passes the rows kept, named by their row numbers
    r <- gwr_saved(f, dep = "CRIME", covs = c("INC", "HOVAL"), xVar = "X", yVar = "Y", showLocal = TRUE, maps = FALSE)
    expect_equal(r$coef$keys, c("(Intercept)", "INC", "HOVAL"))
    expect_equal(r$coef$titles, c("GWR b: Intercept", "GWR b: INC", "GWR b: HOVAL"))
    expect_equal(r$t$titles, c("GWR t: Intercept", "GWR t: INC", "GWR t: HOVAL"))
    expect_equal(r$coef$rows, as.integer(rownames(f)))
    for (j in 1:3) {
        expect_equal(as.numeric(r$coef$values[[j]]), as.numeric(r$local[[paste0("b", j)]]))
        expect_equal(as.numeric(r$t$values[[j]]), as.numeric(r$local[[paste0("t", j)]]))
    }
})
