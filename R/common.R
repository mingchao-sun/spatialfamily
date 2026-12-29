# Helpers shared by the spatial analyses. Nothing here depends on jamovi except sp_guard (jmvcore::reject).

sp_fmt <- function(x, d = 3) formatC(x, format = "f", digits = d, drop0trailing = TRUE)

# Turn engine errors into readable jamovi messages.
sp_guard <- function(expr) tryCatch(expr, error = function(e) jmvcore::reject(conditionMessage(e), code = ""))

# Shows the "Select ... to begin" hint (the notes element is hidden otherwise).
sp_empty <- function(res, html) {
    res$notes$setContent(html)
    res$notes$setVisible(TRUE)
}

# Notices (shown in the results tree with their severity). type: "info", "warning" or "strong".
sp_notice <- function(self, name, content, type = "info") {
    nt <- switch(type, strong = jmvcore::NoticeType$STRONG_WARNING, warning = jmvcore::NoticeType$WARNING, jmvcore::NoticeType$INFO)
    notice <- jmvcore::Notice$new(self$options, name = name, type = nt, content = content)
    tryCatch({ self$results$insert(.sp_i18n$n, notice); .sp_i18n$n <- .sp_i18n$n + 1 }, error = function(e) NULL)
    invisible(NULL)
}

# Heading of the confidence interval columns, from the chosen level.
sp_ci_title <- function(table, level) {
    ttl <- jmvcore::format(xl("{}% Confidence Interval"), level)
    for (cl in c("lo", "hi")) table$getColumn(cl)$setSuperTitle(ttl)
}

sp_bt <- function(v) paste0("`", v, "`")

# The weights options as a plain list for sp_build_weights().
sp_wopts <- function(o) {
    list(source = o$wSource, file = o$wFile, idfield = if (is.null(o$wIdField)) "" else o$wIdField, method = o$wMethod,
         k = o$wK, dband = o$wDist, power = o$wPower, cutoff = o$wCutoff, order = o$wOrder, cumul = o$wCumul,
         symm = o$wSymm, lonlat = o$wLonLat, xvar = o$xVar, yvar = o$yVar, idvar = o$idVar, style = o$wStyle)
}

# Complete cases of the analysis variables, the coordinates and the id. Returns the data frame (jamovi row numbers kept as row names) and the count dropped.
sp_sample <- function(data, vars, o) {
    need <- vars
    if (identical(o$wSource, "coords")) {
        if (is.null(o$xVar) || is.null(o$yVar)) stop(xl("Select the two coordinate variables (x / longitude and y / latitude)."), call. = FALSE)
        need <- c(need, o$xVar, o$yVar)
    }
    if (!is.null(o$idVar)) need <- c(need, o$idVar)
    need <- unique(need)
    df <- data[, need, drop = FALSE]
    keep <- stats::complete.cases(df)
    n_drop <- sum(!keep)
    sp_missing_stop(df, keep, o)
    df <- df[keep, , drop = FALSE]
    if (nrow(df) < 10) stop(xl("Fewer than 10 complete observations."), call. = FALSE)
    list(df = df, n_drop = n_drop)
}

# Option "Missing values" set to "Stop the analysis" (the five cross-section analyses; the others have no such option and
# drop the rows): stops with the number of rows and the variables when any row is incomplete.
sp_missing_stop <- function(df, keep, o) {
    miss <- tryCatch(o$missing, error = function(e) NULL)            # jmvcore stops on an option the analysis does not have
    if (!identical(miss, "stop") || all(keep)) return(invisible(NULL))
    which <- names(df)[vapply(df, function(x) any(is.na(x)), logical(1))]
    stop(jmvcore::format(xl("{n} row(s) have missing values in {vars}. The analysis stops, because dropping rows would change which units are neighbours (the weights are built from the rows that are used). Fill in the missing values, exclude those rows with a filter if leaving them out is intended, or set Missing values to Drop the rows."),
                         n = sum(!keep), vars = paste(which, collapse = ", ")), call. = FALSE)
}

# Builds the weights for the sample. Returns list(w = weights object, W = styled matrix, desc).
sp_weights <- function(df, o) {
    s <- sp_wopts(o)
    if (identical(s$method, "auto")) s$method <- if (identical(s$source, "boundary")) "queen" else "knn"
    w <- sp_build_weights(df, s)
    W <- sp_style(w$B, o$wStyle)
    list(w = w, W = W, rowstd = identical(o$wStyle, "W"), s = s)
}

# Notices about the weights (description, units without neighbours) and about the dropped rows.
sp_weights_notices <- function(self, wt, n_drop = 0) {
    sm <- sp_summary(wt$w$B)
    style <- switch(wt$s$style, W = xl("The weights are row-standardised."), B = xl("The weights are used as built (binary or distance-based)."),
                    C = xl("The weights are globally standardised."), "")
    sp_notice(self, ".weights", paste(wt$w$desc, style, jmvcore::format(xl("{n} units with {mean} neighbours on average."), n = sm$n, mean = sprintf("%.1f", sm$mean))))
    if (sm$islands > 0)
        sp_notice(self, ".islands", sprintf(xl("%d unit(s) have no neighbours; their local statistics are not defined and they add nothing to the global ones."), sm$islands), "warning")
    sp_weights_warnings(self, wt$w)
    if (identical(wt$s$style, "W")) {          # rows whose weights sum to zero or less cannot be row-standardised
        bad <- sum(sm$nnb > 0 & as.numeric(Matrix::rowSums(wt$w$B)) <= 0)
        if (bad > 0) sp_notice(self, ".rowsum", jmvcore::format(xl("{n} unit(s) have neighbours whose weights sum to zero or less (negative weights in the file), so row-standardisation cannot apply to them and they are treated as units without neighbours."), n = bad), "warning")
    }
    sp_notice_dropped(self, n_drop, weights = TRUE)
    invisible(sm)
}

# Notices about how the weights were built: ties at the k-th nearest neighbour and shared locations, higher orders (built
# from symmetric links), and the order ignored for inverse distance from coordinates.
sp_weights_warnings <- function(self, w) {
    if (isTRUE(w$ties > 0) || isTRUE(w$dups > 0))
        sp_notice(self, ".ties", paste(c(
            if (isTRUE(w$ties > 0)) jmvcore::format(xl("{n} unit(s) have ties at the distance of their {kth} nearest neighbour, so which of the tied units become neighbours depends on the order of the rows in the data."), n = w$ties, kth = sp_ordinal(w$k)),
            if (isTRUE(w$dups > 0)) jmvcore::format(xl("{n} unit(s) share their location with another unit (for example several properties in one building) and are each other's nearest neighbours at distance zero."), n = w$dups)), collapse = " "), "warning")
    if (isTRUE(w$order_applied))
        sp_notice(self, ".order", paste(c(jmvcore::format(xl("Neighbours of order {order} are built from symmetric links: two units are first-order neighbours if either names the other."), order = as.integer(w$order)),
                                          if (isTRUE(w$asym_first)) xl("The first-order links here were not symmetric, so this adds links.")), collapse = " "))
    if (isTRUE(w$order_ignored))
        sp_notice(self, ".orderidw", jmvcore::format(xl("The order of neighbours ({order}) is ignored for inverse distance weights from coordinates."), order = as.integer(w$order)), "warning")
}

# 1st, 2nd, 3rd, 4th, ..., 11th, 12th, 13th, 21st, ... (each form translatable, for example 5th = 5番目, 第 5 个)
sp_ordinal <- function(k) {
    k <- as.integer(k)
    f <- if (k %% 100 %in% 11:13) xl("{k}th") else switch(as.character(k %% 10), "1" = xl("{k}st"), "2" = xl("{k}nd"), "3" = xl("{k}rd"), xl("{k}th"))
    jmvcore::format(f, k = k)
}

# Notices about coordinates that look like degrees (longitude / latitude option off) or swapped (option on), from their
# names: lat, lon, lng, long, latitude or longitude (also in camelCase, xLon). Ranges alone are not used, because ordinary
# projected coordinates (Columbus's X and Y, for example) fall within the ranges of degrees too.
sp_coord_notices <- function(self, df, o) {
    if (!identical(o$wSource, "coords") && !is.null(o$wSource)) return(invisible(NULL))
    if (is.null(o$xVar) || is.null(o$yVar)) return(invisible(NULL))
    tok <- function(v) tolower(strsplit(gsub("([a-z])([A-Z])", "\\1 \\2", v), "[^A-Za-z]+")[[1]])
    isLat <- function(v) any(tok(v) %in% c("lat", "latitude"))
    isLon <- function(v) any(tok(v) %in% c("lon", "lng", "long", "longitude"))
    if (!isTRUE(o$wLonLat)) {
        if (isLat(o$xVar) || isLon(o$xVar) || isLat(o$yVar) || isLon(o$yVar))
            sp_notice(self, ".degnames", jmvcore::format(xl("The coordinate variables ({x}, {y}) are named like longitude and latitude, but the option 'Coordinates are longitude / latitude' is off, so the distances treat degrees as planar units and are distorted. Tick the option if they are degrees."), x = o$xVar, y = o$yVar), "warning")
    } else if (isLat(o$xVar) || isLon(o$yVar)) {
        sp_notice(self, ".swapped", jmvcore::format(xl("The coordinate variables seem to be swapped: X / longitude is '{x}' and Y / latitude is '{y}'."), x = o$xVar, y = o$yVar), "warning")
    }
    invisible(NULL)
}

# weights = TRUE (the analyses that build weights or kernels from the rows used) adds that dropping units changes which
# units are neighbours.
sp_notice_dropped <- function(self, n_drop, weights = FALSE) {
    if (n_drop > 0) sp_notice(self, ".dropped", if (weights)
        jmvcore::format(xl("{n} observation(s) with missing values were dropped. The weights are built from the remaining units, so dropping units changes which units are neighbours."), n = n_drop)
        else sprintf(xl("%d observation(s) with missing values were dropped."), n_drop))
}


# ---------------------------------------------------------------- plots ----

sp_cols_lisa <- c("High-High" = "#d7191c", "Low-Low" = "#2c7bb6", "Low-High" = "#8fc3e6", "High-Low" = "#f4a261", "Hot spot" = "#d7191c", "Cold spot" = "#2c7bb6", "Not significant" = "#d9d9d9")

# Polygon table for ggplot2: one row per vertex with unit and ring ids.
sp_poly_df <- function(geom, value = NULL) {
    do.call(rbind, lapply(seq_along(geom), function(u) {
        do.call(rbind, lapply(seq_along(geom[[u]]), function(r) {
            m <- geom[[u]][[r]]
            data.frame(x = m[, 1], y = m[, 2], unit = u, ring = r, value = if (is.null(value)) NA else value[u])
        }))
    }))
}

sp_theme_map <- function() {
    ggplot2::theme(axis.title = ggplot2::element_blank(), panel.grid = ggplot2::element_blank())
}

sp_aspect <- function(xy, lonlat) {
    if (lonlat) 1 / cos(mean(xy[, 2]) * pi / 180) else 1
}

# state: list(xy, geom, lonlat, B (optional), value, discrete, title)
sp_map_state <- function(w, value = NULL, links = FALSE, maxlinks = 15000) {
    st <- list(xy = w$xy, lonlat = w$lonlat, value = value, geom = NULL, seg = NULL)
    if (!is.null(w$geom) && length(w$geom) <= 20000) st$poly <- sp_poly_df(w$geom, value)
    if (links && !is.null(w$xy)) {
        A <- (w$B != 0); A <- A | Matrix::t(A)
        T <- Matrix::summary(as(Matrix::triu(A, 1), "TsparseMatrix"))
        if (nrow(T) > maxlinks) T <- T[sort(sample.int(nrow(T), maxlinks)), , drop = FALSE]
        st$seg <- data.frame(x = w$xy[T$i, 1], y = w$xy[T$i, 2], xend = w$xy[T$j, 1], yend = w$xy[T$j, 2])
    }
    st
}

sp_map_plot <- function(st, ggtheme, discrete = TRUE, palette = sp_cols_lisa, fill_label = "", point_size = NULL) {
    p <- ggplot2::ggplot()
    asp <- sp_aspect(st$xy, st$lonlat)
    if (!is.null(st$poly)) {
        if (is.null(st$value)) {
            p <- p + ggplot2::geom_polygon(data = st$poly, ggplot2::aes(x = x, y = y, group = interaction(unit, ring)), fill = "#f2f2f2", colour = "#7f7f7f", linewidth = 0.2)
        } else {
            st$poly$value <- if (discrete) factor(st$poly$value, levels = names(palette)) else st$poly$value
            # show.legend = TRUE (here and for points below): since ggplot2 3.5 a class without units gets a key in its
            # colour only then, so the legend lists every class
            p <- p + ggplot2::geom_polygon(data = st$poly, ggplot2::aes(x = x, y = y, group = interaction(unit, ring), fill = value), colour = "#7f7f7f", linewidth = 0.15,
                                           show.legend = if (discrete) TRUE else NA)
        }
    } else if (!is.null(st$value)) {
        d <- data.frame(x = st$xy[, 1], y = st$xy[, 2], value = if (discrete) factor(st$value, levels = names(palette)) else st$value)
        p <- p + ggplot2::geom_point(data = d, ggplot2::aes(x = x, y = y, colour = value), size = if (is.null(point_size)) max(0.8, min(3, 120 / sqrt(nrow(d)))) else point_size,
                                     show.legend = if (discrete) TRUE else NA)
    } else {
        d <- data.frame(x = st$xy[, 1], y = st$xy[, 2])
        p <- p + ggplot2::geom_point(data = d, ggplot2::aes(x = x, y = y), size = max(0.6, min(2.5, 100 / sqrt(nrow(d)))), colour = "#333333")
    }
    if (!is.null(st$seg))
        p <- p + ggplot2::geom_segment(data = st$seg, ggplot2::aes(x = x, y = y, xend = xend, yend = yend), colour = "#e07a1f", linewidth = 0.3, alpha = 0.8)
    p <- p + ggtheme + sp_theme_map()      # jamovi's theme object carries colour scales: add it first so that ours replace them
    if (!is.null(st$value)) {
        if (discrete) {
            p <- p + (if (!is.null(st$poly)) ggplot2::scale_fill_manual(values = palette, drop = FALSE, name = fill_label, na.value = "#ffffff")
                      else ggplot2::scale_colour_manual(values = palette, drop = FALSE, name = fill_label))
        } else {
            p <- p + (if (!is.null(st$poly)) ggplot2::scale_fill_gradient2(low = "#2c7bb6", mid = "#f7f7f7", high = "#d7191c", midpoint = 0, name = fill_label)
                      else ggplot2::scale_colour_gradient2(low = "#2c7bb6", mid = "#f7f7f7", high = "#d7191c", midpoint = 0, name = fill_label))
        }
    }
    p + ggplot2::coord_fixed(ratio = asp) + ggplot2::labs(x = NULL, y = NULL)
}

# Moran scatterplot: standardised value against its spatial lag; points coloured by a class when given. pal: the classes'
# colours, named by class, in the order of the map's legend.
sp_scatter_plot <- function(z, Wz, ggtheme, varname, slope = NULL, cls = NULL, pal = NULL) {
    d <- data.frame(z = z, Wz = Wz)
    p <- ggplot2::ggplot(d, ggplot2::aes(x = z, y = Wz)) +
        ggplot2::geom_hline(yintercept = 0, colour = "#999999", linewidth = 0.3) + ggplot2::geom_vline(xintercept = 0, colour = "#999999", linewidth = 0.3)
    if (!is.null(cls)) {
        if (is.null(pal)) pal <- stats::setNames(unname(sp_cols_lisa), xlv(names(sp_cols_lisa)))
        d$cls <- factor(cls, levels = names(pal))
        p <- p + ggplot2::geom_point(data = d, ggplot2::aes(colour = cls), size = 1.8, alpha = 0.85, show.legend = TRUE) +
            ggplot2::scale_colour_manual(values = pal, drop = FALSE, name = NULL)
    } else p <- p + ggplot2::geom_point(size = 1.8, alpha = 0.7, colour = "#2c7bb6")
    # the least squares line of the points, with its intercept: with row-standardised weights the intercept is about 0
    # and the slope is Moran's I; with weights that are not (binary, globally standardised) the spatial lag does not
    # average zero, and a line through the origin missed the points
    cf <- unname(stats::coef(stats::lm(Wz ~ z, d)))
    a <- if (is.null(slope)) cf[1] else 0
    b <- if (is.null(slope)) cf[2] else slope
    p + ggplot2::geom_abline(intercept = a, slope = b, colour = "#d7191c", linewidth = 0.7) +
        ggplot2::labs(x = jmvcore::format(xl("{var} (standardised)"), var = varname), y = xl("Spatial lag of the standardised value")) + ggtheme
}

# Is the weights source set up well enough to run?
sp_ready <- function(o) {
    if (identical(o$wSource, "coords")) return(!is.null(o$xVar) && !is.null(o$yVar))
    !is.null(o$idVar) && length(sp_norm_files(o$wFile)) > 0
}

# The "to begin" hint. Each analysis passes its own complete sentences for the two weights sources.
sp_ready_msg <- function(o, coords, file) paste0("<p>", if (identical(o$wSource, "coords")) coords else file, "</p>")

sp_hist_plot <- function(nnb, ggtheme) {
    d <- data.frame(k = nnb)
    ggplot2::ggplot(d, ggplot2::aes(x = k)) +
        ggplot2::geom_bar(fill = "#2c7bb6", width = 0.8) +
        # whole numbers only on both axes (with every unit at 5 neighbours the axis read 4.6, 4.8, 5.0, ...)
        ggplot2::scale_x_continuous(breaks = function(l) { b <- unique(round(pretty(l))); b[b >= l[1] & b <= l[2]] }) +
        ggplot2::scale_y_continuous(breaks = function(l) { b <- unique(round(pretty(l))); b[b >= l[1] & b <= l[2]] }) +
        ggplot2::labs(x = xl("Number of neighbours"), y = xl("Units")) + ggtheme
}

# Map of a numeric value at point locations (GWR coefficients or t values), diverging scale centred at zero.
sp_value_map <- function(s, ggtheme) {
    d <- data.frame(x = s$x, y = s$y, v = s$v)
    asp <- sp_aspect(cbind(s$x, s$y), isTRUE(s$lonlat))
    p <- ggplot2::ggplot(d, ggplot2::aes(x = x, y = y, colour = v)) +
        ggplot2::geom_point(size = max(1.2, min(4.5, 160 / sqrt(nrow(d)))), alpha = 0.95) + ggtheme + sp_theme_map()
    lim <- max(abs(d$v), na.rm = TRUE)
    if (isTRUE(s$t)) {
        p <- p + ggplot2::scale_colour_gradientn(colours = c("#2c7bb6", "#abd9e9", "#f2f2f2", "#fdae61", "#d7191c"), values = c(0, 0.3, 0.5, 0.7, 1),
                                                 limits = c(-max(lim, 2.5), max(lim, 2.5)), name = s$label)
    } else if (min(d$v, na.rm = TRUE) > 0 || max(d$v, na.rm = TRUE) < 0) {
        # every local coefficient has the same sign: a scale from light to the sign's colour over their range, so that
        # the variation shows (a scale centred at zero drew them all in nearly the same colour)
        pos <- min(d$v, na.rm = TRUE) > 0
        p <- p + ggplot2::scale_colour_gradient(low = if (pos) "#fddbc7" else "#2c7bb6", high = if (pos) "#d7191c" else "#d1e5f0", name = s$label)
    } else {
        p <- p + ggplot2::scale_colour_gradient2(low = "#2c7bb6", mid = "#f2f2f2", high = "#d7191c", midpoint = 0, name = s$label)
    }
    p + ggplot2::coord_fixed(ratio = asp) + ggplot2::labs(x = NULL, y = NULL)
}


# ---- translation of strings built in R code -----------------------------------------------
# jmvcore::. () only works inside an R6 method; the helpers of this module are plain functions,
# so every analysis entry point and plot method stores a translator here first (sp_tr_set(self)).
.sp_i18n <- new.env()
sp_tr_set <- function(self) {
    .sp_i18n$f <- function(text) tryCatch(self$options$translate(text), error = function(e) text)
    .sp_i18n$n <- 1
    invisible(NULL)
}
xl <- function(text) {
    f <- .sp_i18n$f
    if (is.null(f)) text else f(text)
}
xlv <- function(v) vapply(as.character(v), xl, "", USE.NAMES = FALSE)

# Every table cell holding a numeric NA becomes a missing cell. jmvcore sends a numeric NA as a double, which jamovi shows
# as "NaN"; a logical NA is sent as missing and shown blank. Called on exit from the .run of the five cross-section
# analyses and the spatial panel (for example the indirect effect of a covariate without a spatial lag, or standard
# errors that are missing).
sp_na_cells <- function(group) {
    for (it in group$items) {
        if (inherits(it, "Group") || inherits(it, "Array")) sp_na_cells(it)
        else if (inherits(it, "Table") && it$rowCount > 0) {
            for (cl in it$columns) for (cell in cl$cells) {
                v <- cell$value
                if (is.numeric(v) && length(v) == 1 && is.na(v) && !is.nan(v)) cell$setValue(NA)
            }
        }
    }
    invisible(NULL)
}

# The tables that list every unit (Local's "Table of all units", GWR's "Table of local estimates") show at most
# sp_row_limit units, the first ones in data order: jamovi's table code takes longer for each row the more rows the table
# already has (2,000 rows took about 2.5 minutes; at 2,000 units 400 rows add about 4.6 s). Only the table is limited:
# every other number, count, map and saved column uses all units.
sp_row_limit <- 400L
sp_limit_note <- function(table, shown, n) {
    if (n > shown)
        table$setNote("limit", jmvcore::format(xl("The table shows the first {shown} of the {n} units, in data order. Every other result uses all units. To get the values of every unit, use Save to Dataset."),
                                               shown = sp_count(shown), n = sp_count(n)))
}

# A count with thousands separators (50,000).
sp_count <- function(x) formatC(as.numeric(x), format = "d", big.mark = ",")
