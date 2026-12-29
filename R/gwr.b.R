# jamovi analysis class: geographically weighted regression.

gwrClass <- R6::R6Class(
    "gwrClass",
    inherit = gwrBase,
    private = list(

        .init = function() {
            sp_tr_set(self)
            o <- self$options; res <- self$results
            nm <- c("(Intercept)", o$covs)
            for (j in seq_along(nm)) res$summary$addRow(rowKey = j, values = list(term = nm[j]))
            rows <- c(n = xl("Observations"), bw = xl("Bandwidth"), enp = xl("Effective number of parameters"), rss = xl("Residual sum of squares"), r2 = xl("R-squared"), aicc = "AICc")
            for (k in names(rows)) res$diag$addRow(rowKey = k, values = list(item = rows[[k]]))
            if (isTRUE(o$showLocal)) {
                lt <- res$local
                for (j in seq_along(nm)) {
                    lt$addColumn(name = paste0("b", j), title = nm[j], type = "number")
                    lt$addColumn(name = paste0("t", j), title = paste("t:", nm[j]), type = "number")
                }
            }
        },

        .run = function() {
            on.exit(try(sp_na_cells(self$results), silent = TRUE), add = TRUE)   # numeric NA cells shown blank, not "NaN"
            sp_tr_set(self)
            o <- self$options; res <- self$results
            if (is.null(o$dep) || length(o$covs) == 0 || is.null(o$xVar) || is.null(o$yVar)) {
                sp_empty(res, xl("<p>Select a dependent variable, at least one covariate and the two coordinate variables to begin.</p>"))
                return()
            }
            vars <- c(o$dep, o$covs, o$xVar, o$yVar, o$idVar)
            df <- self$data[, unique(vars), drop = FALSE]
            keep <- stats::complete.cases(df); n_drop <- sum(!keep)
            sp_guard(sp_missing_stop(df, keep, o))
            df <- df[keep, , drop = FALSE]
            n <- nrow(df)
            if (n < 20) jmvcore::reject(xl("Fewer than 20 complete observations."), code = "")
            y <- sp_num(df[[o$dep]])
            Xc <- vapply(o$covs, function(v) sp_num(df[[v]]), numeric(n))
            Xc <- matrix(Xc, n, dimnames = list(NULL, o$covs))
            if (any(apply(Xc, 2, stats::sd) == 0)) jmvcore::reject(xl("A covariate has no variation."), code = "")
            X <- cbind(`(Intercept)` = 1, Xc)
            xy <- cbind(sp_num(df[[o$xVar]]), sp_num(df[[o$yVar]]))
            if (o$wLonLat && (any(abs(xy[, 1]) > 180) || any(abs(xy[, 2]) > 90)))
                jmvcore::reject(xl("The coordinates are not valid longitude / latitude degrees; untick the longitude/latitude option for projected coordinates."), code = "")
            ndup <- 0L
            if (anyDuplicated(xy)) {
                dup <- sum(duplicated(xy)); ndup <- sum(duplicated(xy) | duplicated(xy, fromLast = TRUE))
                if (dup > 0.2 * n) jmvcore::reject(jmvcore::format(xl("{dup} of the {n} units share a location with an earlier unit (more than 20%); geographically weighted regression needs mostly distinct locations."), dup = dup, n = n), code = "")
            }
            adaptive <- identical(o$bwType, "adaptive")
            bw <- if (identical(o$bwMethod, "manual")) o$bw else NULL
            if (!is.null(bw) && bw <= 0) jmvcore::reject(xl("Enter a positive bandwidth."), code = "")
            tick <- function() private$.checkpoint(FALSE)
            fit <- sp_guard(sp_gwr(y, X, xy, o$wLonLat, o$kernel, adaptive, bw, if (identical(o$bwMethod, "cv")) "cv" else "aicc", tick))

            sp_notice_dropped(self, n_drop, weights = TRUE)
            sp_coord_notices(self, df, list(wSource = "coords", xVar = o$xVar, yVar = o$yVar, wLonLat = o$wLonLat))
            if (ndup > 0) sp_notice(self, ".dupgwr", jmvcore::format(xl("{n} units share their location with another unit; they get the same weights in every local regression. Above 20% of the units the analysis is refused."), n = ndup), "warning")
            size <- jmvcore::format(xl("{n} observations."), n = n)
            kern <- switch(o$kernel, bisquare = xl("Bi-square kernel."), gaussian = xl("Gaussian kernel."), exponential = xl("Exponential kernel."),
                           tricube = xl("Tricube kernel."), boxcar = xl("Box-car kernel."))
            width <- if (adaptive) jmvcore::format(xl("Adaptive bandwidth: {k} nearest neighbours."), k = round(fit$bw))
                     else jmvcore::format(if (o$wLonLat) xl("Fixed bandwidth: {bw} km.") else xl("Fixed bandwidth: {bw} (coordinate units)."),
                                          bw = trimws(formatC(fit$bw, digits = 5, format = "g")))
            chosen <- if (!is.null(bw)) xl("The bandwidth was set manually.")
                      else if (identical(o$bwMethod, "cv")) xl("The bandwidth was selected by cross-validation.")
                      else xl("The bandwidth was selected by AICc.")
            sp_notice(self, ".gwr", paste(size, kern, width, chosen))
            if (adaptive && fit$bw < 2 * ncol(X) + 5)
                sp_notice(self, ".smallbw", xl("The bandwidth is small relative to the number of coefficients; local estimates may be unstable."), "warning")

            nm <- colnames(X); p <- ncol(X)
            st <- res$summary
            for (j in seq_len(p)) {
                b <- fit$beta[, j]; qs <- stats::quantile(b, c(0, 0.25, 0.5, 0.75, 1), names = FALSE)
                st$setRow(rowKey = j, values = list(ols = fit$ols_coef[j], olsse = fit$ols_se[j], min = qs[1], q1 = qs[2], med = qs[3], q3 = qs[4], max = qs[5],
                                                    nsig = 100 * mean(abs(fit$tval[, j]) > 1.96)))
            }
            st$setNote("n", xl("Quartiles of the local coefficients over the units; the last column is the share of units where the local coefficient is significant at about 5% (|t| > 1.96; not adjusted for multiple testing)."))

            dt <- res$diag
            set <- function(k, a, b = NA) dt$setRow(rowKey = k, values = list(gwr = a, ols = b))
            set("n", n, n); set("bw", fit$bw); set("enp", fit$enp, p); set("rss", fit$rss, sum((y - X %*% fit$ols_coef)^2))
            set("r2", fit$r2, fit$ols_r2); set("aicc", fit$aicc, fit$ols_aicc)
            dt$setNote("n", xl("A lower AICc than OLS means the spatially varying model fits better after the extra flexibility is penalised. The effective number of parameters is 2 tr(S) - tr(S'S)."))

            if (isTRUE(o$showLocal)) {
                lt <- res$local; lt$deleteRows()
                ids <- if (!is.null(o$idVar)) as.character(df[[o$idVar]]) else rownames(df)
                nshow <- min(n, sp_row_limit)                                     # at most sp_row_limit rows
                for (i in seq_len(nshow)) {
                    v <- list(id = ids[i], x = xy[i, 1], y = xy[i, 2], fitted = fit$yhat[i], r2 = fit$localR2[i])
                    for (j in seq_len(p)) { v[[paste0("b", j)]] <- fit$beta[i, j]; v[[paste0("t", j)]] <- fit$tval[i, j] }
                    lt$addRow(rowKey = i, values = v)
                }
                sp_limit_note(lt, nshow, n)
            }

            if (isTRUE(o$maps)) {
                stat <- if (identical(o$mapStat, "t")) fit$tval else fit$beta
                isT <- identical(o$mapStat, "t")
                lab <- if (isT) xl("{var}: t value") else xl("{var}: coefficient")
                for (j in 2:p) res$mapPlots$get(key = nm[j])$setState(list(x = xy[, 1], y = xy[, 2], v = stat[, j], label = jmvcore::format(lab, var = nm[j]), lonlat = o$wLonLat, t = isT))
                res$mapInt$setState(list(x = xy[, 1], y = xy[, 2], v = stat[, 1], label = jmvcore::format(lab, var = xl("Intercept")), lonlat = o$wLonLat, t = isT))
            }

            rn <- rownames(df)
            if (isTRUE(o$saveR2) && res$saveR2$isNotFilled()) { res$saveR2$setRowNums(rn); res$saveR2$setValues(as.numeric(fit$localR2)) }
            if (isTRUE(o$saveResid) && res$saveResid$isNotFilled()) { res$saveResid$setRowNums(rn); res$saveResid$setValues(as.numeric(fit$resid)) }
            # one column per term, intercept included; the keys are the term names, so a column keeps its term when
            # covariates are added, removed or reordered (the outputs are cleared when the covariates change)
            if (isTRUE(o$saveCoef) && res$saveCoef$isNotFilled())
                private$.saveTerms(res$saveCoef, nm, fit$beta, rn, xl("GWR b: {term}"), xl("Local coefficient of {term} in the geographically weighted regression"))
            if (isTRUE(o$saveT) && res$saveT$isNotFilled())
                private$.saveTerms(res$saveT, nm, fit$tval, rn, xl("GWR t: {term}"), xl("Local t value of {term} in the geographically weighted regression"))
        },

        .saveTerms = function(out, nm, M, rn, title, desc) {
            lab <- ifelse(nm == "(Intercept)", xl("Intercept"), nm)
            fill <- function(s) vapply(lab, function(l) jmvcore::format(s, term = l), "", USE.NAMES = FALSE)
            out$set(keys = nm, titles = fill(title), descriptions = fill(desc), measureTypes = rep("continuous", length(nm)))
            out$setRowNums(rn)
            for (j in seq_along(nm)) out$setValues(index = j, values = as.numeric(M[, j]))
        },

        .plotMap = function(image, ggtheme, theme, ...) {
            sp_tr_set(self)
            s <- image$state
            if (is.null(s)) return(FALSE)
            print(sp_value_map(s, ggtheme))
            TRUE
        },

        .plotMapInt = function(image, ggtheme, theme, ...) {
            sp_tr_set(self)
            s <- image$state
            if (is.null(s)) return(FALSE)
            print(sp_value_map(s, ggtheme))
            TRUE
        }
    )
)
if (!exists("xl", mode = "function")) xl <- function(text) text   # translator; defined in common.R inside the module
