# jamovi analysis class: industrial agglomeration and regional specialisation indices.

aggClass <- R6::R6Class(
    "aggClass",
    inherit = aggBase,
    private = list(

        .run = function() {
            sp_tr_set(self)
            o <- self$options; res <- self$results
            if (is.null(o$region) || is.null(o$industry) || is.null(o$value)) {
                sp_empty(res, xl("<p>Select the region, the industry and the employment (or output) variable to begin.</p>"))
                return()
            }
            vars <- unique(c(o$region, o$industry, o$value, o$firms))
            df <- self$data[, vars, drop = FALSE]
            keep <- stats::complete.cases(df); n_drop <- sum(!keep); df <- df[keep, , drop = FALSE]
            v <- sp_num(df[[o$value]])
            if (any(v < 0)) jmvcore::reject(xl("The employment (or output) variable must not be negative."), code = "")
            f <- if (!is.null(o$firms)) sp_num(df[[o$firms]]) else NULL
            if (!is.null(f) && any(f < 0)) jmvcore::reject(xl("The number of establishments must not be negative."), code = "")
            M <- sp_guard(sp_agg_matrix(df[[o$region]], df[[o$industry]], v, f))
            E <- M$E
            if (nrow(E) < 3) jmvcore::reject(xl("At least three regions are needed."), code = "")
            if (ncol(E) < 2) jmvcore::reject(xl("At least two industries are needed."), code = "")
            if (sum(E) <= 0) jmvcore::reject(xl("The total employment is zero."), code = "")
            dup <- sum(duplicated(paste(df[[o$region]], df[[o$industry]])))
            sp_notice(self, ".agg", sprintf(xl("%d regions, %d industries, total %s."), nrow(E), ncol(E), format(sum(E), big.mark = ",")))
            if (dup > 0) sp_notice(self, ".dup", sprintf(xl("%d repeated region-industry rows were summed."), dup))
            sp_notice_dropped(self, n_drop)
            if (is.null(M$N)) sp_notice(self, ".plants", xl("No establishment counts were given, so the plant Herfindahl H is taken as 0 and gamma = G / (1 - ∑x²); this overstates concentration in industries with few large plants."))
            else sp_notice(self, ".plants", xl("H is approximated from the establishment counts, assuming equal-sized plants within a region-industry cell."))

            ind <- sp_agg_industry(E, M$N)
            ind <- ind[order(switch(o$sortBy, gamma = -ind$gamma, gini = -ind$gini, total = -ind$total, name = ind$industry)), , drop = FALSE]
            it <- res$industryTable; it$deleteRows()
            for (k in seq_len(nrow(ind))) {
                r <- ind[k, ]
                it$addRow(rowKey = k, values = list(industry = r$industry, total = r$total, share = r$share, nreg = as.integer(r$nreg), hhi = r$hhi, G = r$G,
                                                    H = if (is.na(r$H)) NA_real_ else r$H, gamma = r$gamma, gini = r$gini))
            }
            it$setNote("n", xl("G = sum of squared differences between the industry's regional shares and the regions' shares of total employment; gamma = Ellison-Glaeser index (about 0 = as concentrated as a random allocation, above 0.05 clearly concentrated, above 0.02 moderately); Gini = locational Gini of Krugman (0 = the industry is spread like total employment, 1 = all in one region)."))

            if (isTRUE(o$showRegion)) {
                rg <- sp_agg_region(E)
                rt <- res$regionTable; rt$deleteRows()
                for (k in seq_len(nrow(rg))) rt$addRow(rowKey = k, values = as.list(rg[k, ]))
                rt$setNote("n", xl("Krugman index = sum over industries of |industry share in the region - industry share in the rest of the economy| (0 = same structure as the rest, 2 = completely different)."))
            }

            if (isTRUE(o$saveLQ) && res$saveLQ$isNotFilled()) {
                LQ <- sp_agg_lq(E)
                # cell values for every kept row (repeated rows get the same value)
                lqv <- LQ[cbind(match(as.character(df[[o$region]]), rownames(E)), match(as.character(df[[o$industry]]), colnames(E)))]
                res$saveLQ$setRowNums(rownames(df)); res$saveLQ$setValues(as.numeric(lqv))
            }
        }
    )
)
if (!exists("xl", mode = "function")) xl <- function(text) text   # translator; defined in common.R inside the module
