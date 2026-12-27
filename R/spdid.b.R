# jamovi analysis class: difference-in-differences with spatial spillovers (distance rings, lagged treatment, Conley standard errors).

cn <- function(v, nm) { m <- matrix(v, ncol = 1); colnames(m) <- nm; m }

# The upper limits of the rings typed by the user; NULL when empty or invalid (the run reports the problem).
sp_parse_rings <- function(s) {
    if (is.null(s) || !nzchar(trimws(s))) return(numeric(0))
    cuts <- suppressWarnings(as.numeric(trimws(strsplit(gsub(";", ",", s), ",")[[1]])))
    if (anyNA(cuts) || any(cuts <= 0) || is.unsorted(cuts, strictly = TRUE)) return(NULL)
    cuts
}

sp_ring_labels <- function(cuts, lonlat) {
    vapply(seq_along(cuts), function(k) jmvcore::format(if (lonlat) xl("Ring {from}-{to} km") else xl("Ring {from}-{to}"),
        from = if (k == 1) "0" else formatC(cuts[k - 1], format = "g"), to = formatC(cuts[k], format = "g")), "")
}

spdidClass <- R6::R6Class(
    "spdidClass",
    inherit = spdidBase,
    private = list(

        .init = function() {
            sp_tr_set(self)
            o <- self$options; res <- self$results
            sp_ci_title(res$coef, o$level)
            cuts <- sp_parse_rings(o$rings)
            if (is.null(cuts)) cuts <- numeric(0)
            lab <- sp_ring_labels(cuts, isTRUE(o$wLonLat))
            terms <- c(xl("Treatment"), lab, if (isTRUE(o$lagTreat)) xl("W × Treatment"), o$covs)
            for (i in seq_along(terms)) res$coef$addRow(rowKey = i, values = list(term = terms[i]))
            ft <- res$fit
            add <- function(k, label) ft$addRow(rowKey = k, values = list(item = label))
            add("n", xl("Observations")); add("N", xl("Units")); add("T", xl("Periods")); add("tr", xl("Treated unit-periods")); add("ev", xl("Units ever treated"))
            for (k in seq_along(lab)) add(paste0("ring", k), jmvcore::format(xl("Unit-periods in {ring}"), ring = lab[k]))
            add("r2", xl("R-squared of the transformed model"))
        },

        .run = function() {
            sp_tr_set(self)
            o <- self$options; res <- self$results
            if (is.null(o$dep) || is.null(o$treat) || is.null(o$timeVar) || is.null(o$idVar)) {
                sp_empty(res, xl("<p>Select the outcome, the treatment indicator, the time period and the unit ID to begin.</p>"))
                return()
            }
            cuts <- sp_parse_rings(o$rings)
            if (is.null(cuts)) jmvcore::reject(xl("Enter the upper limits of the distance rings as increasing positive numbers separated by commas, for example 5, 10, 20."), code = "")
            needXY <- length(cuts) > 0 || identical(o$se, "conley")
            if (needXY && identical(o$wSource, "adjacency"))
                jmvcore::reject(xl("Distance rings and Conley standard errors need coordinates or a boundary file (polygon centroids), not a neighbour list."), code = "")
            if (!length(cuts) && !isTRUE(o$lagTreat))
                jmvcore::reject(xl("Enter distance rings and/or tick the spatially lagged treatment; otherwise this is an ordinary two-way fixed effects DID."), code = "")
            if (!sp_ready(o)) {
                sp_empty(res, sp_ready_msg(o,
                    coords = xl("Select the two coordinate variables (X / longitude and Y / latitude) under <i>Spatial Weights</i> to begin."),
                    file = xl("Select the weights file under <i>Spatial Weights</i> to begin.")))
                return()
            }
            if (identical(o$se, "conley") && o$conleyBw <= 0) jmvcore::reject(xl("Enter a positive distance bandwidth for the Conley standard errors."), code = "")

            sp <- sp_guard(sp_sample(self$data, c(o$dep, o$treat, o$covs, o$timeVar), o))
            df <- sp$df
            tv <- df[[o$treat]]
            d <- if (is.factor(tv)) {
                if (nlevels(droplevels(tv)) != 2) jmvcore::reject(xl("The treatment must be a 0/1 indicator (or a variable with two levels; the second is treated)."), code = "")
                as.numeric(droplevels(tv) == levels(droplevels(tv))[2])
            } else sp_num(tv)
            if (!all(d %in% c(0, 1))) jmvcore::reject(xl("The treatment must be 0 or 1: 1 when the unit is treated in that period."), code = "")
            if (all(d == 0) || all(d == 1)) jmvcore::reject(xl("The treatment has no variation."), code = "")
            y <- sp_num(df[[o$dep]])

            u <- as.character(df[[o$idVar]])
            units <- sort(unique(if (is.numeric(df[[o$idVar]])) as.numeric(u) else u)); units <- as.character(units)
            N <- length(units)
            tt <- df[[o$timeVar]]
            tl <- if (is.factor(tt)) levels(droplevels(tt)) else as.character(sort(unique(tt)))
            T <- length(tl)
            ui <- match(u, units); ti <- match(as.character(tt), tl)
            if (anyDuplicated(paste(ui, ti))) jmvcore::reject(xl("A unit appears more than once in the same period."), code = "")
            if (T < 2) jmvcore::reject(xl("At least two periods are needed."), code = "")

            first <- df[match(seq_len(N), ui), , drop = FALSE]
            wt <- sp_guard(sp_weights(first, o))
            xy <- wt$w$xy
            if (needXY && is.null(xy)) jmvcore::reject(xl("Coordinates or a boundary file are needed for distance rings and Conley standard errors."), code = "")

            TR <- matrix(NA_real_, N, T); TR[cbind(ui, ti)] <- d
            X <- cbind(Treatment = d)
            Dm <- NULL
            if (!is.null(xy) && needXY) Dm <- sp_guard(sp_dist_matrix(xy, wt$w$lonlat))
            ringCount <- NULL
            lab <- sp_ring_labels(cuts, wt$w$lonlat)
            if (length(cuts)) {
                dmin <- sp_did_nearest(Dm, TR)
                ring <- sp_did_rings(dmin, TR, cuts)
                rv <- ring[cbind(ui, ti)]
                for (k in seq_along(cuts)) X <- cbind(X, cn(as.numeric(rv == k), lab[k]))
                ringCount <- vapply(seq_along(cuts), function(k) sum(rv == k), 1L)
                if (any(ringCount == 0)) jmvcore::reject(sprintf(xl("No untreated unit-period falls in %s; change the ring limits."), lab[which(ringCount == 0)[1]]), code = "")
            }
            if (isTRUE(o$lagTreat)) {
                T0 <- TR; T0[is.na(T0)] <- 0
                WD <- as.matrix(wt$W %*% T0)
                X <- cbind(X, `W × Treatment` = WD[cbind(ui, ti)])
            }
            if (length(o$covs)) for (v in o$covs) X <- cbind(X, cn(sp_num(df[[v]]), v))

            tick <- function() private$.checkpoint(FALSE)
            fit <- sp_guard(sp_did_fit(y, X, ui, ti, o$se, Dm, if (identical(o$se, "conley")) o$conleyBw else NULL, o$conleyLag, o$effects, tick))

            sp_notice_dropped(self, sp$n_drop)
            size <- jmvcore::format(xl("{n} observations, {units} units, {periods} periods."), n = length(y), units = N, periods = T)
            fe <- switch(o$effects, twoway = xl("Unit and time fixed effects."), unit = xl("Unit fixed effects."), time = xl("Time fixed effects."))
            errors <- switch(o$se,
                cluster = jmvcore::format(xl("Standard errors are clustered by unit ({g} clusters)."), g = N),
                robust = xl("Standard errors are heteroskedasticity-robust."),
                conley = jmvcore::format(if (wt$w$lonlat) xl("Standard errors are Conley spatial HAC (distance bandwidth {bw} km, serial lag {lag}).")
                                         else xl("Standard errors are Conley spatial HAC (distance bandwidth {bw}, serial lag {lag})."),
                                         bw = formatC(o$conleyBw, format = "g"), lag = o$conleyLag))
            sp_notice(self, ".did", paste(size, fe, errors))
            if (length(cuts)) sp_notice(self, ".rings", jmvcore::format(
                if (wt$w$lonlat) xl("Ring effects compare untreated units whose nearest treated unit is within the ring, in that period, with untreated units farther than {max} km. A treated unit has no ring.")
                else xl("Ring effects compare untreated units whose nearest treated unit is within the ring, in that period, with untreated units farther than {max}. A treated unit has no ring."),
                max = formatC(max(cuts), format = "g")))
            if (isTRUE(o$lagTreat)) sp_notice(self, ".lag", xl("W × Treatment is the weighted share of a unit's neighbours that are treated (weights style as chosen)."))

            q <- stats::qt(1 - (1 - o$level / 100) / 2, fit$dfres)
            cf <- fit$coef; tb <- res$coef
            for (i in seq_len(nrow(cf)))
                tb$setRow(rowKey = i, values = list(est = cf$est[i], se = cf$se[i], z = cf$est[i] / cf$se[i], p = 2 * stats::pt(-abs(cf$est[i] / cf$se[i]), fit$dfres),
                                                    lo = cf$est[i] - q * cf$se[i], hi = cf$est[i] + q * cf$se[i]))
            dfnote <- switch(o$se,
                cluster = xl("Dependent variable: {dep}. t statistics with {df} degrees of freedom (number of clusters minus one)."),
                robust = xl("Dependent variable: {dep}. t statistics with {df} degrees of freedom (observations minus coefficients and fixed effects)."),
                conley = xl("Dependent variable: {dep}. t statistics with {df} degrees of freedom (number of units minus one)."))
            tb$setNote("n", jmvcore::format(dfnote, dep = o$dep, df = fit$dfres))
            tb$setNote("did", xl("With staggered adoption or effects that differ over time, two-way fixed effects can be biased (Goodman-Bacon, 2021). Spillovers also contaminate the control group when the rings are too small."))

            ft <- res$fit
            set <- function(k, v) ft$setRow(rowKey = k, values = list(value = v))
            set("n", fit$n); set("N", N); set("T", T); set("tr", sum(d == 1)); set("ev", length(unique(ui[d == 1])))
            if (length(cuts)) for (k in seq_along(cuts)) set(paste0("ring", k), ringCount[k])
            set("r2", fit$r2w)
        }
    )
)
if (!exists("xl", mode = "function")) xl <- function(text) text   # translator; defined in common.R inside the module
