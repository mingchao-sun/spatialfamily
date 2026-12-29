# jamovi analysis class: local spatial autocorrelation (local Moran's I, Getis-Ord Gi / Gi*).

lisaClass <- R6::R6Class(
    "lisaClass",
    inherit = lisaBase,
    private = list(

        .init = function() {
            sp_tr_set(self)
            isG <- self$options$stat %in% c("gistar", "gi")
            levs <- if (isG) c("Hot spot", "Cold spot", "Not significant") else c("High-High", "Low-Low", "High-Low", "Low-High", "Not significant")
            ct <- self$results$counts
            for (l in levs) ct$addRow(rowKey = l, values = list(cls = xl(l)))
        },

        .run = function() {
            on.exit(try(sp_na_cells(self$results), silent = TRUE), add = TRUE)   # numeric NA cells shown blank, not "NaN"
            sp_tr_set(self)
            o <- self$options; res <- self$results
            if (is.null(o$var) || !sp_ready(o)) {
                sp_empty(res, sp_ready_msg(o,
                    coords = xl("Select a variable, and select the two coordinate variables (X / longitude and Y / latitude) under <i>Spatial Weights</i> to begin."),
                    file = xl("Select a variable, and select the unit ID variable and the weights file under <i>Spatial Weights</i> to begin.")))
                return()
            }
            sp <- sp_guard(sp_sample(self$data, o$var, o))
            wt <- sp_guard(sp_weights(sp$df, o))
            df <- sp$df; n <- nrow(df)
            x <- sp_num(df[[o$var]])
            if (stats::sd(x) == 0) jmvcore::reject(xl("The variable has no variation."), code = "")
            set.seed(o$seed)
            tick <- function() private$.checkpoint(FALSE)
            isG <- o$stat %in% c("gistar", "gi")
            if (!isG) {
                li <- sp_guard(sp_local_moran(x, wt$W, o$nperm, "two.sided", tick))
                stat <- li$Ii; zst <- li$z; p <- li$p
                Wz <- li$Wz; zc <- li$zs
            } else {
                lg <- sp_guard(sp_local_g(x, wt$w$B, o$wStyle, star = identical(o$stat, "gistar"), nperm = o$nperm, alt = "two.sided", tick = tick))
                stat <- lg$G; zst <- lg$G; p <- lg$p
                zc <- x - mean(x); Wz <- as.numeric(wt$W %*% zc)
            }
            padj <- sp_adjust_p(p, o$adjust)
            if (!isG) cls <- sp_lisa_class(zc, Wz, padj, o$alpha)
            else cls <- ifelse(is.na(padj) | padj > o$alpha, "Not significant", ifelse(stat > 0, "Hot spot", "Cold spot"))
            levs <- if (isG) c("Hot spot", "Cold spot", "Not significant") else c("High-High", "Low-Low", "High-Low", "Low-High", "Not significant")
            cls <- factor(cls, levels = levs)

            sp_weights_notices(self, wt, sp$n_drop)
            sp_coord_notices(self, sp$df, o)
            statname <- switch(o$stat, localmoran = xl("Local Moran's I"), gistar = xl("Getis-Ord Gi*"), gi = xl("Getis-Ord Gi"))
            method <- switch(o$adjust,
                none = xl("{stat}: {n} permutations (conditional on each unit's own value), significance level {alpha}, no multiple-testing adjustment."),
                fdr = xl("{stat}: {n} permutations (conditional on each unit's own value), significance level {alpha}, Benjamini-Hochberg false discovery rate."),
                bonferroni = xl("{stat}: {n} permutations (conditional on each unit's own value), significance level {alpha}, Bonferroni adjustment."))
            sp_notice(self, ".method", jmvcore::format(method, stat = statname, n = o$nperm, alpha = o$alpha))

            # the definition of the p-value, and whether Bonferroni can flag any unit with this many permutations
            pmin2 <- 2 / (o$nperm + 1)
            pnote <- jmvcore::format(xl("p-values: two-sided conditional permutation test, p = 2 min(k_ge + 1, k_le + 1) / (R + 1), at most 1, where R = {perms} permutations and k_ge (k_le) counts the permuted statistics at or above (at or below) the observed one. The smallest possible p-value is {pmin}."),
                                     perms = o$nperm, pmin = sp_fmt(pmin2, 4))
            res$counts$setNote("p", pnote)
            if (identical(o$adjust, "bonferroni")) {
                m <- sum(!is.na(p)); best <- min(1, m * pmin2)
                if (best > o$alpha)
                    sp_notice(self, ".bonferroni", jmvcore::format(xl("With {units} units and {perms} permutations the smallest possible Bonferroni-adjusted p-value is {p}, above the significance level {alpha}, so no unit can be significant. At least {needed} permutations are needed."),
                                                                   units = m, perms = o$nperm, p = sp_fmt(best, 4), alpha = o$alpha, needed = as.integer(ceiling(2 * m / o$alpha - 1))), "warning")
            }

            ct <- res$counts
            tab <- table(cls)
            for (l in levs) ct$setRow(rowKey = l, values = list(n = as.integer(tab[[l]]), pct = 100 * as.numeric(tab[[l]]) / n))

            if (isTRUE(o$showUnits)) {
                ut <- res$units; ut$deleteRows()
                ids <- if (!is.null(o$idVar)) as.character(df[[o$idVar]]) else rownames(df)
                lagx <- as.numeric(wt$W %*% x)
                nshow <- min(n, sp_row_limit)                                     # at most sp_row_limit rows
                for (i in seq_len(nshow))
                    ut$addRow(rowKey = i, values = list(id = ids[i], x = x[i], lag = lagx[i], stat = stat[i], z = zst[i], p = p[i], padj = padj[i], cls = xl(as.character(cls[i]))))
                ut$setNote("p", pnote)
                sp_limit_note(ut, nshow, n)
            }

            pal <- list(levs = levs, cols = unname(sp_cols_lisa[levs]))     # unnamed vectors: jamovi's state storage may drop names
            if (isTRUE(o$map)) {
                if (!is.null(wt$w$xy)) res$clusterMap$setState(list(st = sp_map_state(wt$w, value = as.character(cls)), pal = pal, label = switch(o$stat, localmoran = "LISA", gistar = "Gi*", gi = "Gi")))
                else { res$clusterMap$setVisible(FALSE); sp_notice(self, ".nomap", xl("A map needs coordinates or a boundary file.")) }   # no empty plot
            }
            if (isTRUE(o$scatter)) {
                zs <- zc / sqrt(sum(zc^2) / n)
                res$scatterPlot$setState(list(z = zs, Wz = as.numeric(wt$W %*% zs), cls = as.character(cls), name = o$var, pal = pal))
            }

            code <- c("Not significant" = 0, "High-High" = 1, "Hot spot" = 1, "Low-Low" = 2, "Cold spot" = 2, "Low-High" = 3, "High-Low" = 4)
            rn <- rownames(df)
            if (isTRUE(o$saveCluster) && res$saveCluster$isNotFilled()) {
                res$saveCluster$setRowNums(rn); res$saveCluster$setValues(as.integer(code[as.character(cls)]))
            }
            if (isTRUE(o$saveStat) && res$saveStat$isNotFilled()) {
                res$saveStat$setRowNums(rn); res$saveStat$setValues(as.numeric(stat))          # I_i for local Moran, the z-score for Gi and Gi*
            }
            if (isTRUE(o$saveP) && res$saveP$isNotFilled()) {
                res$saveP$setRowNums(rn); res$saveP$setValues(as.numeric(p))                   # permutation p-value, not adjusted
            }
            if (isTRUE(o$savePadj) && res$savePadj$isNotFilled()) {
                res$savePadj$setRowNums(rn); res$savePadj$setValues(as.numeric(padj))
            }
        },

        .plotMap = function(image, ggtheme, theme, ...) {
            sp_tr_set(self)
            s <- image$state
            if (is.null(s)) return(FALSE)
            st <- s$st
            if (!is.null(st$poly$value)) st$poly$value <- xlv(st$poly$value)
            if (!is.null(st$value)) st$value <- xlv(st$value)
            print(sp_map_plot(st, ggtheme, discrete = TRUE, palette = stats::setNames(s$pal$cols, xlv(s$pal$levs)), fill_label = s$label))
            TRUE
        },

        .plotScatter = function(image, ggtheme, theme, ...) {
            sp_tr_set(self)
            s <- image$state
            if (is.null(s)) return(FALSE)
            pal <- stats::setNames(s$pal$cols, xlv(s$pal$levs))                # the map's classes, colours and order
            p <- sp_scatter_plot(s$z, s$Wz, ggtheme, s$name, cls = xlv(s$cls), pal = pal)
            print(p + ggplot2::scale_colour_manual(values = pal, name = NULL, drop = FALSE))
            TRUE
        }
    )
)
if (!exists("xl", mode = "function")) xl <- function(text) text   # translator; defined in common.R inside the module
