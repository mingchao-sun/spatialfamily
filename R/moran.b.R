# jamovi analysis class: global spatial autocorrelation (Moran's I, Geary's C, Getis-Ord G).

moranClass <- R6::R6Class(
    "moranClass",
    inherit = moranBase,
    private = list(

        .init = function() {
            sp_tr_set(self)
            o <- self$options; tb <- self$results$global
            for (v in o$vars) {
                tb$addRow(rowKey = paste(v, "I"), values = list(var = v, stat = xl("Moran's I")))
                if (isTRUE(o$geary)) tb$addRow(rowKey = paste(v, "C"), values = list(var = v, stat = xl("Geary's C")))
                if (isTRUE(o$getisG)) tb$addRow(rowKey = paste(v, "G"), values = list(var = v, stat = xl("Getis-Ord G")))
            }
        },

        .run = function() {
            on.exit(try(sp_na_cells(self$results), silent = TRUE), add = TRUE)   # numeric NA cells shown blank, not "NaN"
            sp_tr_set(self)
            o <- self$options; res <- self$results
            if (length(o$vars) == 0 || !sp_ready(o)) {
                sp_empty(res, sp_ready_msg(o,
                    coords = xl("Select one or more variables, and select the two coordinate variables (X / longitude and Y / latitude) under <i>Spatial Weights</i> to begin."),
                    file = xl("Select one or more variables, and select the unit ID variable and the weights file under <i>Spatial Weights</i> to begin.")))
                return()
            }
            sp <- sp_guard(sp_sample(self$data, o$vars, o))
            wt <- sp_guard(sp_weights(sp$df, o))
            sp_weights_notices(self, wt, sp$n_drop)
            sp_coord_notices(self, sp$df, o)
            S <- sp_S(wt$W)
            set.seed(o$seed)
            tb <- res$global
            inf <- o$inference
            tick <- function() private$.checkpoint(FALSE)
            for (v in o$vars) {
                x <- sp_num(sp$df[[v]])
                if (stats::sd(x) == 0) jmvcore::reject(sprintf(xl("The variable '%s' has no variation."), v), code = "")
                m <- sp_guard(sp_moran(x, wt$W, inf, o$alt, o$nperm, S, tick))
                tb$setRow(rowKey = paste(v, "I"), values = list(est = m$stat, exp = m$expect, sd = sqrt(m$var), z = m$z, p = m$p))
                if (isTRUE(o$geary)) {
                    g <- sp_guard(sp_geary(x, wt$W, inf, o$alt, o$nperm, S, tick))
                    tb$setRow(rowKey = paste(v, "C"), values = list(est = g$stat, exp = g$expect, sd = sqrt(g$var), z = g$z, p = g$p))
                }
                if (isTRUE(o$getisG)) {
                    gg <- tryCatch(sp_globalG(x, wt$W, if (inf == "permutation") "permutation" else "normality", o$alt, o$nperm, S, tick),
                                   error = function(e) { tb$setNote(paste("G", v), sprintf(xl("Getis-Ord G for '%s': %s"), v, conditionMessage(e))); NULL })
                    if (!is.null(gg))
                        tb$setRow(rowKey = paste(v, "G"), values = list(est = gg$stat, exp = gg$expect, sd = sqrt(gg$var), z = gg$z, p = gg$p))
                }
                if (isTRUE(o$scatter)) {
                    z <- (x - mean(x)) / stats::sd(x)
                    res$scatterPlots$get(key = v)$setState(list(z = z, Wz = as.numeric(wt$W %*% z), name = v))
                }
            }
            tb$setNote("inf", switch(inf,
                randomisation = xl("Inference: analytical, under randomisation."),
                normality = xl("Inference: analytical, under normality."),
                permutation = sprintf(xl("Inference: %d random permutations (pseudo p-values)."), o$nperm)))
        },

        .plotScatter = function(image, ggtheme, theme, ...) {
            sp_tr_set(self)
            st <- image$state
            if (is.null(st)) return(FALSE)
            print(sp_scatter_plot(st$z, st$Wz, ggtheme, st$name))
            TRUE
        }
    )
)
if (!exists("xl", mode = "function")) xl <- function(text) text   # translator; defined in common.R inside the module
