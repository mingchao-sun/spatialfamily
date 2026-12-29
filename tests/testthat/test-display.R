# Display faults (each was seen in jamovi with the fork that shares this code; each test fails on version 1.0.0).
d <- utils::read.csv(sp_data("columbus.csv"))

test_that("no numeric NA in table cells (jamovi shows it as NaN)", {
    # SLX with HOVAL not lagged: its indirect effect has no standard error
    r <- run_analysis(sreg, d, dep = "CRIME", covs = "INC", noLag = "HOVAL", xVar = "X", yVar = "Y", model = "slx", nsim = 0)
    bad <- character(0)
    for (cl in r$effectsTable$columns) for (i in seq_len(r$effectsTable$rowCount)) {
        v <- r$effectsTable$getCell(rowNo = i, cl$name)$value
        if (is.numeric(v) && length(v) == 1 && is.na(v) && !is.nan(v)) bad <- c(bad, paste(i, cl$name))
    }
    expect_equal(bad, character(0))
})

test_that("Moran scatterplot: the line is the points' least squares line, with its intercept", {
    abline_of <- function(z, Wz) {
        b <- ggplot2::ggplot_build(sp_scatter_plot(z, Wz, ggplot2::theme_minimal(), "x"))
        a <- Filter(function(l) all(c("intercept", "slope") %in% names(l)), b$data)
        a[[length(a)]][1, c("intercept", "slope")]
    }
    set.seed(3); z <- as.numeric(scale(rnorm(40))); Wz <- 3 + 2 * z + rnorm(40, sd = 0.3)   # binary weights: the lag does not average 0
    l <- abline_of(z, Wz); f <- stats::coef(stats::lm(Wz ~ z))
    expect_equal(c(l$intercept, l$slope), unname(f), tolerance = 1e-10)
})

test_that("GWR maps: coefficients of one sign show their variation", {
    lum <- function(col) { m <- grDevices::col2rgb(col) / 255; drop(c(0.2126, 0.7152, 0.0722) %*% m) }
    v <- seq(72, 78, length.out = 30)
    s <- list(x = seq_along(v), y = rev(seq_along(v)), v = v, label = "b", lonlat = FALSE, t = FALSE)
    cl <- ggplot2::ggplot_build(sp_value_map(s, ggplot2::theme_minimal()))$data[[1]]$colour
    expect_gt(abs(lum(cl[1]) - lum(cl[30])), 0.3)
})

test_that("no empty map with a neighbour list file", {
    nl <- list(idVar = "id", wSource = "adjacency", wFile = sp_data("columbus_edges.csv"))
    expect_false(do.call(run_analysis, c(list(swm, d), nl))$linkMap$visible)
    expect_false(do.call(run_analysis, c(list(lisa, d), nl, list(var = "CRIME", nperm = 99)))$clusterMap$visible)
})

test_that("Local: the legend gives every class its colour, also classes with no units", {
    opts <- lisaOptions$new(var = "CRIME", xVar = "X", yVar = "Y", nperm = 99, alpha = 0.001)   # every unit "Not significant"
    an <- lisaClass$new(options = opts, data = d); an$init(); an$run()
    pv <- an$.__enclos_env__$private
    grDevices::pdf(NULL); on.exit(grDevices::dev.off())
    pv$.plotMap(an$results$clusterMap, ggtheme = ggplot2::theme_grey(), theme = NULL)
    b <- ggplot2::ggplot_build(ggplot2::last_plot())
    g <- ggplot2::ggplotGrob(ggplot2::last_plot())
    leg <- g$grobs[[grep("guide-box", g$layout$name)[1]]]$grobs[[1]]
    keys <- leg$grobs[grep("^key", leg$layout$name)]
    drawn <- vapply(keys, function(k) any(vapply(k$children[-1], function(ch) !inherits(ch, "zeroGrob"), TRUE)), TRUE)
    expect_equal(sum(drawn), 5)
})

test_that("neighbour histogram: whole numbers on both axes", {
    brk <- function(nnb, axis) { b <- ggplot2::ggplot_build(sp_hist_plot(nnb, ggplot2::theme_minimal())); v <- b$layout$panel_params[[1]][[axis]]$breaks; v[!is.na(v)] }
    expect_true(all(brk(rep(5, 49), "x") == round(brk(rep(5, 49), "x"))))
    nnb <- c(rep(0, 9), rep(1, 10), rep(2, 9), rep(3, 7), rep(4, 6), rep(5, 3), rep(6, 4), 8)
    expect_true(all(brk(nnb, "y") == round(brk(nnb, "y"))))
})

test_that("comparison of models: log-likelihood, AIC and BIC with decimals", {
    r <- run_analysis(sreg, d, dep = "CRIME", covs = c("INC", "HOVAL"), xVar = "X", yVar = "Y", compare = TRUE, nsim = 0)
    for (cl in c("ll", "aic", "bic")) expect_true(grepl("zto", r$compareTable$getColumn(cl)$format))
})

test_that("several weights files: the message says how the file list works", {
    expect_error(sp_pick_files(c(sp_data("nc.shp"), sp_data("nc.dbf"), sp_data("nc.geojson")), "boundary"), "Browse adds the files")
})

test_that("no numeric NA in the spatial panel's tables", {
    pan <- utils::read.csv(sp_data("columbus_panel.csv"))
    r <- run_analysis(span, pan, dep = "y", covs = "x1", noLag = "x2", timeVar = "time", idVar = "id", wSource = "adjacency",
                      wFile = sp_data("columbus_edges.csv"), model = "slx", nsim = 0)
    bad <- 0
    for (cl in r$effectsTable$columns) for (i in seq_len(r$effectsTable$rowCount)) {
        v <- r$effectsTable$getCell(rowNo = i, cl$name)$value
        if (is.numeric(v) && length(v) == 1 && is.na(v) && !is.nan(v)) bad <- bad + 1
    }
    expect_equal(bad, 0)
})
