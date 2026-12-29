# jamovi analysis class: build and describe the spatial weights.

swmClass <- R6::R6Class(
    "swmClass",
    inherit = swmBase,
    private = list(

        .init = function() {
            sp_tr_set(self)
            tb <- self$results$summary
            rows <- c(units = xl("Units"), links = xl("Links (non-zero weights)"), pct = xl("Share of non-zero weights (%)"),
                      mean = xl("Neighbours per unit: mean"), min = xl("Neighbours per unit: minimum"), max = xl("Neighbours per unit: maximum"),
                      islands = xl("Units without neighbours"), ncomp = xl("Connected components"), largest = xl("Largest component (units)"),
                      s0 = xl("Sum of the weights (S0)"))
            for (k in names(rows)) tb$addRow(rowKey = k, values = list(item = rows[[k]]))
        },

        .run = function() {
            on.exit(try(sp_na_cells(self$results), silent = TRUE), add = TRUE)   # numeric NA cells shown blank, not "NaN"
            sp_tr_set(self)
            o <- self$options; res <- self$results
            if (!sp_ready(o)) {
                sp_empty(res, sp_ready_msg(o,
                    coords = xl("Select the two coordinate variables (X / longitude and Y / latitude) under <i>Spatial Weights</i> to begin."),
                    file = xl("Select the unit ID variable and the weights file under <i>Spatial Weights</i> to begin.")))
                return()
            }
            sp <- sp_guard(sp_sample(self$data, character(0), o))
            wt <- sp_guard(sp_weights(sp$df, o))
            sm <- sp_weights_notices(self, wt, sp$n_drop)
            sp_coord_notices(self, sp$df, o)

            tb <- res$summary
            cnt <- function(k, v) tb$setRow(rowKey = k, values = list(count = as.integer(v)))
            val <- function(k, v) tb$setRow(rowKey = k, values = list(value = v))
            cnt("units", sm$n); cnt("links", sm$links); val("pct", sm$pct); val("mean", sm$mean); cnt("min", sm$min); cnt("max", sm$max)
            cnt("islands", sm$islands); cnt("ncomp", sm$ncomp); cnt("largest", max(tabulate(sm$comp))); val("s0", sum(wt$W))
            tb$setNote("sym", if (sm$symmetric) xl("The links are symmetric.") else xl("The links are not symmetric."))

            nt <- res$nbTable; nt$deleteRows()
            tab <- table(sm$nnb)
            for (k in names(tab)) nt$addRow(rowKey = k, values = list(k = as.integer(k), n = as.integer(tab[[k]]), pct = 100 * as.numeric(tab[[k]]) / sm$n))

            if (isTRUE(o$linkPlot)) {
                if (!is.null(wt$w$xy)) res$linkMap$setState(sp_map_state(wt$w, links = TRUE))
                else { res$linkMap$setVisible(FALSE); sp_notice(self, ".nomap", xl("A map needs coordinates or a boundary file.")) }   # no empty plot
            }
            if (isTRUE(o$histPlot)) res$nbHist$setState(list(nnb = sm$nnb))
        },

        .plotLinks = function(image, ggtheme, theme, ...) {
            sp_tr_set(self)
            if (is.null(image$state)) return(FALSE)
            print(sp_map_plot(image$state, ggtheme))
            TRUE
        },

        .plotHist = function(image, ggtheme, theme, ...) {
            sp_tr_set(self)
            if (is.null(image$state)) return(FALSE)
            print(sp_hist_plot(image$state$nnb, ggtheme))
            TRUE
        }
    )
)
