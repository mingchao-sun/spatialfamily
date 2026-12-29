if (!exists("xl", mode = "function")) xl <- function(text) text   # translator; defined in common.R inside the module
# Spatial weights engine. Base R and Matrix only; nothing here depends on jamovi.
#
# A weights object is a list:
#   B       sparse n x n matrix of raw link weights (binary, or distance decay), zero diagonal
#   ids     character vector of unit ids (row order of the estimation sample)
#   xy      n x 2 matrix of coordinates (or centroids), or NULL
#   geom    list of polygon rings per unit (boundary files only), or NULL
#   lonlat  TRUE when xy are degrees
#   desc    one line that describes how the weights were built
# sp_style() turns B into the matrix used by the statistics.

sp_num <- function(x) if (is.factor(x)) as.numeric(as.character(x)) else as.numeric(x)

# ---------------------------------------------------------------- distances ----

sp_dist_from <- function(xy, i, lonlat) {
    if (lonlat) {
        r <- pi / 180
        lon <- xy[, 1] * r; lat <- xy[, 2] * r
        a <- sin((lat - lat[i]) / 2)^2 + cos(lat[i]) * cos(lat) * sin((lon - lon[i]) / 2)^2
        6371.0088 * 2 * asin(pmin(1, sqrt(a)))
    } else sqrt((xy[, 1] - xy[i, 1])^2 + (xy[, 2] - xy[i, 2])^2)
}

# Links from coordinates: "knn", "dist" (distance band) or "idw" (inverse distance within a cutoff).
sp_links_coords <- function(xy, method, k = 5, dband = 0, power = 1, cutoff = 0, lonlat = FALSE) {
    n <- nrow(xy)
    if (n < 3) stop(xl("At least 3 units are needed to build spatial weights."), call. = FALSE)
    ii <- vector("list", n); jj <- vector("list", n); xx <- vector("list", n)
    desc <- ""; ties <- 0L; dups <- 0L
    if (method == "knn") {
        if (k < 1 || k >= n) stop(sprintf(xl("The number of nearest neighbours must be between 1 and %d."), n - 1), call. = FALSE)
        for (i in seq_len(n)) {
            d <- sp_dist_from(xy, i, lonlat); d[i] <- Inf
            o <- order(d); nb <- o[seq_len(k)]
            # a tie at the k-th distance (the choice among the tied units follows the row order), and a location shared
            # with another unit
            if (k < n - 1 && d[o[k + 1]] - d[o[k]] <= 1e-12 * max(d[o[k]], 1e-300)) ties <- ties + 1L
            if (d[o[1]] == 0) dups <- dups + 1L
            ii[[i]] <- rep.int(i, k); jj[[i]] <- nb; xx[[i]] <- rep.int(1, k)
        }
        desc <- jmvcore::format(xl("{k} nearest neighbours."), k = k)
    } else if (method == "dist") {
        thr <- dband
        if (thr <= 0) {
            thr <- 0
            for (i in seq_len(n)) { d <- sp_dist_from(xy, i, lonlat); d[i] <- Inf; thr <- max(thr, min(d)) }
            thr <- thr * (1 + 1e-9)
            desc <- jmvcore::format(xl("Distance band with automatic threshold {thr} (the smallest value that leaves no unit without a neighbour)."),
                                    thr = formatC(thr, format = "g", digits = 6))
        } else desc <- jmvcore::format(xl("Distance band with threshold {thr}."), thr = formatC(thr, format = "g", digits = 6))
        for (i in seq_len(n)) {
            d <- sp_dist_from(xy, i, lonlat); d[i] <- Inf
            nb <- which(d <= thr)
            if (any(d == 0)) dups <- dups + 1L                     # a location shared with another unit
            ii[[i]] <- rep.int(i, length(nb)); jj[[i]] <- nb; xx[[i]] <- rep.int(1, length(nb))
        }
    } else if (method == "idw") {
        if (cutoff <= 0 && n > 3000)
            stop(xl("Inverse distance weights without a distance cutoff make a dense matrix; set a cutoff for more than 3000 units."), call. = FALSE)
        if (power <= 0) stop(xl("The distance decay exponent must be positive."), call. = FALSE)
        for (i in seq_len(n)) {
            d <- sp_dist_from(xy, i, lonlat); d[i] <- Inf
            nb <- if (cutoff > 0) which(d <= cutoff) else seq_len(n)[-i]
            if (any(d[nb] <= 0)) stop(xl("Two units have the same location, so inverse distance is undefined; remove duplicates or use nearest neighbours."), call. = FALSE)
            ii[[i]] <- rep.int(i, length(nb)); jj[[i]] <- nb; xx[[i]] <- d[nb]^(-power)
        }
        desc <- if (cutoff > 0)
            jmvcore::format(xl("Inverse distance weights with exponent {power} and cutoff {cutoff}."), power = formatC(power, format = "g"), cutoff = formatC(cutoff, format = "g", digits = 6))
        else jmvcore::format(xl("Inverse distance weights with exponent {power} and no cutoff."), power = formatC(power, format = "g"))
    } else stop(xl("Unknown weights method for coordinates."), call. = FALSE)
    B <- Matrix::sparseMatrix(i = unlist(ii), j = unlist(jj), x = unlist(xx), dims = c(n, n))
    list(B = B, desc = desc, ties = ties, dups = dups)
}

# ------------------------------------------------------------ graph helpers ----

sp_symmetrize <- function(B) {
    # keep the larger weight of the two directions
    Bt <- Matrix::t(B)
    as((B + Bt + abs(B - Bt)) / 2, "CsparseMatrix")
}

# Neighbours of order `order` (the units that need exactly `order` steps); cumulative = also the lower orders.
sp_order <- function(B, order = 1, cumulative = FALSE) {
    if (order <= 1) return(B)
    A <- (B != 0) * 1; A <- as(A, "CsparseMatrix")
    A <- A + Matrix::t(A); A@x[] <- 1; A <- as(A, "CsparseMatrix")
    reach <- A; seen <- A; levels <- list(A)
    for (o in 2:order) {
        nxt <- (reach %*% A); nxt@x[] <- 1
        nxt <- nxt - nxt * seen; nxt <- nxt - Matrix::Diagonal(nrow(A), Matrix::diag(nxt))
        nxt@x[nxt@x < 0] <- 0; nxt <- Matrix::drop0(nxt)
        seen <- seen + nxt; seen@x[] <- 1
        levels[[o]] <- nxt; reach <- nxt
        if (length(nxt@x) == 0) break
    }
    out <- if (cumulative) Reduce(`+`, levels) else levels[[length(levels)]]
    out@x[] <- 1
    as(Matrix::drop0(out), "CsparseMatrix")
}

# Row-standardised ("W"), as supplied ("B") or globally standardised ("C") weights.
sp_style <- function(B, style = "W") {
    B <- as(B, "CsparseMatrix")
    n <- nrow(B)
    if (style == "W") {
        rs <- Matrix::rowSums(B); inv <- ifelse(rs > 0, 1 / rs, 0)
        Matrix::Diagonal(n, inv) %*% B
    } else if (style == "C") {
        B * (n / sum(B))
    } else B
}

sp_neighbours <- function(B) {
    T <- Matrix::summary(as(B, "TsparseMatrix"))
    split(T$j, factor(T$i, levels = seq_len(nrow(B))))
}

# Connected components of the (symmetrised) link graph.
sp_components <- function(B) {
    n <- nrow(B)
    A <- (B != 0) * 1; A <- A + Matrix::t(A)
    nb <- sp_neighbours(A)
    comp <- integer(n); k <- 0L
    for (s in seq_len(n)) {
        if (comp[s] != 0L) next
        k <- k + 1L; comp[s] <- k; stack <- s
        while (length(stack)) {
            v <- stack[length(stack)]; stack <- stack[-length(stack)]
            w <- nb[[v]]; w <- w[comp[w] == 0L]
            if (length(w)) { comp[w] <- k; stack <- c(stack, w) }
        }
    }
    comp
}

sp_summary <- function(B) {
    n <- nrow(B)
    nnb <- as.numeric(Matrix::rowSums(B != 0))
    comp <- sp_components(B)
    list(n = n, links = sum(B != 0), pct = 100 * sum(B != 0) / (n * n),
         mean = mean(nnb), min = min(nnb), max = max(nnb), nnb = nnb,
         islands = sum(nnb == 0), ncomp = max(comp), comp = comp,
         symmetric = isTRUE(all(abs(B - Matrix::t(B)) < 1e-12 * max(1, max(abs(B@x), 0)))))
}

# -------------------------------------------------------------- file readers --

sp_read_dbf <- function(path) {
    con <- file(path, "rb"); on.exit(close(con))
    raw <- readBin(con, "raw", file.info(path)$size)
    nrec <- readBin(raw[5:8], "integer", size = 4, endian = "little")
    hlen <- readBin(raw[9:10], "integer", size = 2, signed = FALSE, endian = "little")
    rlen <- readBin(raw[11:12], "integer", size = 2, signed = FALSE, endian = "little")
    nf <- (hlen - 33) %/% 32
    fn <- character(nf); ft <- character(nf); fl <- integer(nf)
    for (f in seq_len(nf)) {
        o <- 32 + (f - 1) * 32
        fn[f] <- trimws(rawToChar(raw[(o + 1):(o + 11)][raw[(o + 1):(o + 11)] != as.raw(0)]))
        ft[f] <- rawToChar(raw[o + 12]); fl[f] <- as.integer(raw[o + 17])
    }
    out <- vector("list", nf); names(out) <- fn
    start <- cumsum(c(1, fl))[seq_len(nf)]          # offset inside a record, after the deletion flag
    recs <- matrix(raw[hlen + seq_len(nrec * rlen)], nrow = rlen)
    for (f in seq_len(nf)) {
        m <- recs[1 + start[f] - 1 + seq_len(fl[f]), , drop = FALSE]
        s <- vapply(seq_len(nrec), function(r) { b <- m[, r]; b <- b[b != as.raw(0)]; trimws(rawToChar(b)) }, "")
        s <- enc2utf8(iconv(s, "UTF-8", "UTF-8", sub = ""))
        out[[f]] <- if (ft[f] %in% c("N", "F")) suppressWarnings(as.numeric(s)) else s
    }
    as.data.frame(out, stringsAsFactors = FALSE, check.names = FALSE)
}

# Polygon shapefile: a list of units, each a list of rings (numeric matrices with columns x, y).
sp_read_shp <- function(path, dbf = NULL) {
    con <- file(path, "rb"); on.exit(close(con))
    raw <- readBin(con, "raw", file.info(path)$size)
    if (length(raw) < 100 || readBin(raw[1:4], "integer", size = 4, endian = "big") != 9994L)
        stop(xl("This does not look like a shapefile (.shp)."), call. = FALSE)
    stype <- readBin(raw[33:36], "integer", size = 4, endian = "little")
    if (!stype %in% c(5, 15, 25, 31))
        stop(sprintf(xl("The shapefile has geometry type %d; only polygon files are supported."), stype), call. = FALSE)
    pos <- 101; out <- list()
    while (pos + 8 <= length(raw)) {
        clen <- readBin(raw[(pos + 4):(pos + 7)], "integer", size = 4, endian = "big") * 2
        body <- raw[(pos + 8):(pos + 7 + clen)]
        pos <- pos + 8 + clen
        t <- readBin(body[1:4], "integer", size = 4, endian = "little")
        if (t == 0) { out[[length(out) + 1]] <- list(); next }
        np <- readBin(body[37:40], "integer", size = 4, endian = "little")
        npt <- readBin(body[41:44], "integer", size = 4, endian = "little")
        parts <- readBin(body[45:(44 + 4 * np)], "integer", n = np, size = 4, endian = "little")
        o <- 44 + 4 * np
        pts <- readBin(body[(o + 1):(o + 16 * npt)], "double", n = 2 * npt, size = 8, endian = "little")
        pm <- matrix(pts, ncol = 2, byrow = TRUE)
        ends <- c(parts[-1], npt)
        out[[length(out) + 1]] <- lapply(seq_len(np), function(p) pm[(parts[p] + 1):ends[p], , drop = FALSE])
    }
    attrs <- if (!is.null(dbf) && file.exists(dbf)) sp_read_dbf(dbf) else NULL
    if (!is.null(attrs) && nrow(attrs) != length(out)) attrs <- NULL
    list(units = out, attrs = attrs)
}

sp_read_geojson <- function(path) {
    if (!requireNamespace("jsonlite", quietly = TRUE)) stop(xl("Reading GeoJSON needs the jsonlite package."), call. = FALSE)
    g <- jsonlite::fromJSON(path, simplifyVector = FALSE)
    feats <- if (identical(g$type, "FeatureCollection")) g$features else if (identical(g$type, "Feature")) list(g) else stop(xl("The file is not a GeoJSON FeatureCollection."), call. = FALSE)
    ring <- function(r) { m <- matrix(unlist(lapply(r, function(p) c(p[[1]], p[[2]]))), ncol = 2, byrow = TRUE); m }
    units <- lapply(feats, function(f) {
        gm <- f$geometry
        if (is.null(gm)) return(list())
        if (identical(gm$type, "Polygon")) lapply(gm$coordinates, ring)
        else if (identical(gm$type, "MultiPolygon")) unlist(lapply(gm$coordinates, function(p) lapply(p, ring)), recursive = FALSE)
        else stop(sprintf(xl("GeoJSON geometry '%s' is not supported; use Polygon or MultiPolygon features."), gm$type), call. = FALSE)
    })
    props <- lapply(feats, function(f) { p <- f$properties; p[vapply(p, function(v) length(v) == 1 && !is.list(v), TRUE)] })
    keys <- unique(unlist(lapply(props, names)))
    attrs <- if (length(keys)) {
        as.data.frame(stats::setNames(lapply(keys, function(k) {
            v <- lapply(props, function(p) if (is.null(p[[k]])) NA else p[[k]])
            unlist(v)
        }), keys), stringsAsFactors = FALSE, check.names = FALSE)
    } else NULL
    if (!is.null(attrs) && nrow(attrs) != length(units)) attrs <- NULL
    list(units = units, attrs = attrs)
}

# The files chosen with jamovi's File option: a list of list(path, filename) (a character vector of paths is accepted in scripts).
sp_norm_files <- function(f) {
    if (is.null(f) || length(f) == 0) return(list())
    if (is.character(f)) return(lapply(f, function(p) list(path = p, filename = basename(p))))
    if (!is.null(names(f))) return(list(f))
    f
}

# Picks the main file and, for a shapefile, the .dbf that comes with it. kind: "boundary" or "adjacency".
sp_pick_files <- function(files, kind) {
    files <- sp_norm_files(files)
    ext <- vapply(files, function(f) tolower(tools::file_ext(f$filename)), "")
    main_ext <- if (kind == "boundary") c("shp", "geojson", "json") else c("csv", "txt", "gal", "gwt")
    i <- which(ext %in% main_ext)
    if (length(i) == 0)
        stop(if (kind == "boundary") xl("Choose a shapefile (.shp together with its .dbf file) or a GeoJSON file (.geojson / .json).")
             else xl("Choose a neighbour list file (.csv, .txt, .gal or .gwt)."), call. = FALSE)
    if (length(i) > 1) stop(xl("Choose one boundary or neighbour list file (a shapefile may come with its .dbf file). Browse adds the files you choose to the list under it: remove the ones you do not want with the \u00d7 next to their names."), call. = FALSE)
    main <- files[[i]]
    dbf <- NULL
    if (ext[i] == "shp") {
        j <- which(ext == "dbf")
        if (length(j) >= 1) {
            base <- tolower(tools::file_path_sans_ext(main$filename))
            same <- j[tolower(tools::file_path_sans_ext(vapply(files[j], function(f) f$filename, ""))) == base]
            dbf <- files[[if (length(same)) same[1] else j[1]]]$path
        }
    }
    list(path = main$path, filename = main$filename, ext = ext[i], dbf = dbf)
}

sp_read_boundary <- function(fp) {
    if (is.null(fp$path) || !file.exists(fp$path)) stop(sprintf(xl("The file '%s' needs to be selected again."), fp$filename), call. = FALSE)
    b <- if (fp$ext == "shp") sp_read_shp(fp$path, fp$dbf) else sp_read_geojson(fp$path)
    if (any(lengths(b$units) == 0)) stop(xl("The boundary file has units without geometry."), call. = FALSE)
    b
}

# Edge list (csv / txt: from, to [, weight]), GAL or GWT file. Returns a data frame from, to, w (ids as character).
sp_read_edges <- function(fp) {
    path <- fp$path; ext <- fp$ext
    if (is.null(path) || !file.exists(path)) stop(sprintf(xl("The file '%s' needs to be selected again."), fp$filename), call. = FALSE)
    lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
    lines <- gsub("[\"']", "", lines[nzchar(trimws(lines))])
    if (ext == "gal") {
        hd <- strsplit(trimws(lines[1]), "[[:space:],]+")[[1]]
        rest <- lines[-1]
        if (length(rest) %% 2 != 0) stop(xl("The GAL file is not in the expected format."), call. = FALSE)
        from <- character(0); to <- character(0)
        for (r in seq(1, length(rest), by = 2)) {
            h <- strsplit(trimws(rest[r]), "[[:space:],]+")[[1]]
            nb <- strsplit(trimws(rest[r + 1]), "[[:space:],]+")[[1]]
            if (as.integer(h[2]) > 0) { from <- c(from, rep(h[1], length(nb))); to <- c(to, nb) }
        }
        return(data.frame(from = from, to = to, w = 1, stringsAsFactors = FALSE))
    }
    if (ext == "gwt") lines <- lines[-1]
    parts <- strsplit(trimws(lines), "[[:space:],;\t]+")
    nc <- vapply(parts, length, 1L)
    if (any(nc < 2)) stop(xl("Each line of the edge list needs at least two ids (from, to)."), call. = FALSE)
    first <- parts[[1]]
    f1 <- tolower(first[1]); f2 <- tolower(first[2])
    hasHeader <- ext != "gwt" && f1 %in% c("from", "source", "origin", "orig", "i", "id", "unit", "node", "src", "focal") &&
        f2 %in% c("to", "target", "dest", "destination", "j", "neighbor", "neighbour", "nb", "neighbors", "neighbours")
    if (hasHeader) parts <- parts[-1]
    from <- vapply(parts, `[`, "", 1); to <- vapply(parts, `[`, "", 2)
    w <- vapply(parts, function(p) if (length(p) >= 3) suppressWarnings(as.numeric(p[3])) else 1, 1)
    if (anyNA(w)) stop(xl("A weight in the edge list is not a number."), call. = FALSE)
    data.frame(from = from, to = to, w = w, stringsAsFactors = FALSE)
}

# ------------------------------------------------------------------ polygons --

sp_ring_area <- function(m) {
    x <- m[, 1]; y <- m[, 2]; n <- nrow(m)
    s <- x * c(y[-1], y[1]) - c(x[-1], x[1]) * y
    sum(s) / 2
}

# Area-weighted centroid of all rings (signed areas: outer rings and holes have opposite orientation).
sp_centroids <- function(units) {
    t(vapply(units, function(rings) {
        A <- 0; cx <- 0; cy <- 0
        for (m in rings) {
            if (nrow(m) < 3) next
            x <- m[, 1]; y <- m[, 2]; x1 <- c(x[-1], x[1]); y1 <- c(y[-1], y[1])
            cr <- x * y1 - x1 * y; a <- sum(cr) / 2
            A <- A + a; cx <- cx + sum((x + x1) * cr) / 6; cy <- cy + sum((y + y1) * cr) / 6
        }
        if (abs(A) < 1e-14) { m <- do.call(rbind, rings); return(colMeans(m)) }
        c(cx / A, cy / A)
    }, c(0, 0)))
}

# Queen (shared vertex) or rook (shared edge) contiguity between polygons.
sp_contig <- function(units, type = "queen") {
    n <- length(units)
    allv <- do.call(rbind, lapply(units, function(rings) do.call(rbind, rings)))
    tol <- max(diff(range(allv[, 1])), diff(range(allv[, 2])), 1) * 1e-9
    f <- integer(0); ka <- character(0); kb <- character(0)
    for (u in seq_len(n)) for (m in units[[u]]) {
        if (nrow(m) < 2) next
        key <- paste(round(m[, 1] / tol), round(m[, 2] / tol), sep = "_")
        key <- key[-length(key)]
        if (length(key) < 1) next
        a <- key; b <- c(key[-1], key[1])
        if (identical(type, "queen")) { f <- c(f, rep.int(u, length(a))); ka <- c(ka, a) }
        else { lo <- ifelse(a < b, a, b); hi <- ifelse(a < b, b, a); f <- c(f, rep.int(u, length(a))); ka <- c(ka, paste(lo, hi, sep = "|")) }
    }
    d <- unique(data.frame(f = f, k = ka, stringsAsFactors = FALSE))
    d <- d[d$k %in% d$k[duplicated(d$k)], , drop = FALSE]
    if (nrow(d) == 0) return(Matrix::sparseMatrix(i = integer(0), j = integer(0), x = numeric(0), dims = c(n, n)))
    pr <- merge(d, d, by = "k")
    pr <- pr[pr$f.x != pr$f.y, , drop = FALSE]
    A <- Matrix::sparseMatrix(i = pr$f.x, j = pr$f.y, x = 1, dims = c(n, n))
    A@x[] <- 1
    A
}

# ---------------------------------------------------------- building weights --

# Reads the weights options, builds the weights for the rows of `df` (the estimation sample).
# `s` is a plain list: source, file, idfield, method, k, dband, power, cutoff, order, cumul, symm, lonlat, xvar, yvar, idvar.
sp_build_weights <- function(df, s) {
    n <- nrow(df)
    src <- s$source
    desc <- ""; xy <- NULL; geom <- NULL; lonlat <- isTRUE(s$lonlat); ids <- as.character(seq_len(n)); ties <- 0L; dups <- 0L
    if (src == "coords") {
        if (is.null(s$xvar) || is.null(s$yvar)) stop(xl("Select the two coordinate variables (x / longitude and y / latitude)."), call. = FALSE)
        xy <- cbind(sp_num(df[[s$xvar]]), sp_num(df[[s$yvar]]))
        if (!is.null(s$idvar)) ids <- as.character(df[[s$idvar]])
        if (!s$method %in% c("knn", "dist", "idw")) stop(xl("With coordinates choose nearest neighbours, distance band or inverse distance."), call. = FALSE)
        if (lonlat && (any(abs(xy[, 1]) > 180) || any(abs(xy[, 2]) > 90)))
            stop(paste(c(xl("The coordinates are not valid longitude / latitude degrees; untick the longitude/latitude option for projected coordinates."),
                         if (all(abs(xy[, 1]) <= 90) && all(abs(xy[, 2]) <= 180)) xl("The two variables may be swapped: X / longitude takes the longitude and Y / latitude the latitude.")), collapse = " "), call. = FALSE)
        L <- sp_links_coords(xy, s$method, s$k, s$dband, s$power, s$cutoff, lonlat)
        B <- L$B; desc <- paste(xl("Neighbours are computed from the coordinates."), L$desc); ties <- L$ties; dups <- L$dups
    } else {
        if (length(sp_norm_files(s$file)) == 0) stop(xl("Choose the file with the spatial weights."), call. = FALSE)
        fp <- sp_pick_files(s$file, if (src == "boundary") "boundary" else "adjacency")
        if (is.null(s$idvar)) stop(xl("Select the unit id variable that links the data to the file."), call. = FALSE)
        ids <- as.character(df[[s$idvar]])
        if (anyDuplicated(ids)) stop(sprintf(xl("The id variable has repeated values (e.g. '%s'); the weights need one row per unit."), ids[anyDuplicated(ids)]), call. = FALSE)
        if (src == "boundary") {
            b <- sp_read_boundary(fp)
            fid <- if (nzchar(trimws(s$idfield))) {
                if (is.null(b$attrs)) stop(xl("The file has no attribute table to read the id field from."), call. = FALSE)
                if (!trimws(s$idfield) %in% names(b$attrs)) stop(sprintf(xl("The id field '%s' is not in the file. Fields: %s."), trimws(s$idfield), paste(names(b$attrs), collapse = ", ")), call. = FALSE)
                as.character(b$attrs[[trimws(s$idfield)]])
            } else {
                if (length(b$units) != n) stop(sprintf(xl("Without an id field the file's %d units must match the %d data rows in the same order; enter the id field name instead."), length(b$units), n), call. = FALSE)
                ids
            }
            if (anyDuplicated(fid)) stop(xl("The id field in the file has repeated values."), call. = FALSE)
            m <- match(ids, fid)
            if (anyNA(m)) stop(sprintf(xl("%d unit(s) in the data have no match in the file (e.g. '%s'). Check the id variable and the id field (text and numbers must look the same)."), sum(is.na(m)), ids[which(is.na(m))[1]]), call. = FALSE)
            units <- b$units[m]
            cent <- sp_centroids(units)
            if (s$method %in% c("queen", "rook")) {
                B <- sp_contig(units, s$method); desc <- if (identical(s$method, "rook")) xl("Rook contiguity from the boundary file.") else xl("Queen contiguity from the boundary file.")
            } else {
                L <- sp_links_coords(cent, s$method, s$k, s$dband, s$power, s$cutoff, lonlat)
                B <- L$B; desc <- paste(xl("Neighbours are computed from the polygon centroids."), L$desc); ties <- L$ties; dups <- L$dups
            }
            xy <- cent; geom <- units
        } else if (src == "adjacency") {
            e <- sp_read_edges(fp)
            fi <- match(e$from, ids); ti <- match(e$to, ids)
            if (all(is.na(fi) | is.na(ti))) stop(xl("None of the ids in the file match the id variable in the data. Check that they use the same codes."), call. = FALSE)
            ok <- !is.na(fi) & !is.na(ti)
            B <- Matrix::sparseMatrix(i = fi[ok], j = ti[ok], x = e$w[ok], dims = c(n, n))
            desc <- jmvcore::format(xl("Neighbour list from the file ({read} links read, {used} with both units in the data)."), read = nrow(e), used = sum(ok))
        } else stop(xl("Unknown weights source."), call. = FALSE)
    }
    B <- as(B, "CsparseMatrix"); Matrix::diag(B) <- 0; B <- Matrix::drop0(B)
    if (isTRUE(s$symm)) B <- sp_symmetrize(B)
    order_applied <- FALSE; order_ignored <- FALSE; asym_first <- FALSE
    if (s$order > 1 && (src != "coords" || s$method %in% c("knn", "dist"))) {
        asym_first <- !isTRUE(all((B != 0) == (Matrix::t(B) != 0)))
        B <- sp_order(B, s$order, isTRUE(s$cumul)); order_applied <- TRUE
        desc <- paste(desc, jmvcore::format(if (isTRUE(s$cumul)) xl("Neighbours up to order {order} (cumulative).") else xl("Neighbours of order {order}."), order = s$order))
    } else if (s$order > 1) order_ignored <- TRUE
    if (length(B@x) == 0) stop(xl("The weights have no links at all; check the settings (for example a larger distance band)."), call. = FALSE)
    list(B = B, ids = ids, xy = xy, geom = geom, lonlat = lonlat, desc = desc, ties = ties, dups = dups, k = s$k,
         order = s$order, order_applied = order_applied, order_ignored = order_ignored, asym_first = asym_first)
}

# Weights as used by the statistics for the chosen style.
sp_W <- function(w, style = "W") sp_style(w$B, style)
