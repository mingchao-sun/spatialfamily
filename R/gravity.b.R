# jamovi analysis class: gravity model by Poisson pseudo maximum likelihood with high-dimensional fixed effects.

gravityClass <- R6::R6Class(
    "gravityClass",
    inherit = gravityBase,
    private = list(

        # Labels of the chosen fixed effects (also used for the fit table rows).
        .feLabels = function() {
            o <- self$options
            fl <- character(0)
            if (isTRUE(o$feOrigin)) fl <- c(fl, xl("origin"))
            if (isTRUE(o$feDest)) fl <- c(fl, xl("destination"))
            if (isTRUE(o$fePair)) fl <- c(fl, xl("origin-destination pair"))
            if (isTRUE(o$feOrigTime)) fl <- c(fl, xl("origin × period"))
            if (isTRUE(o$feDestTime)) fl <- c(fl, xl("destination × period"))
            if (isTRUE(o$feTime)) fl <- c(fl, xl("period"))
            fl
        },

        .init = function() {
            sp_tr_set(self)
            o <- self$options; res <- self$results
            sp_ci_title(res$coef, o$level)
            ft <- res$fit
            add <- function(k, label) ft$addRow(rowKey = k, values = list(item = label))
            add("n", xl("Observations used")); add("ll", xl("Pseudo log-likelihood")); add("dev", xl("Deviance")); add("r2", xl("Squared correlation of flow and fitted flow"))
            fl <- private$.feLabels()
            for (i in seq_along(fl)) add(paste0("fe", i), jmvcore::format(xl("Fixed effects: {fe} (groups)"), fe = fl[i]))
            if (!identical(o$cluster, "robust")) add("cl", xl("Clusters (smallest)"))
            add("it", xl("Iterations"))
        },

        .run = function() {
            sp_tr_set(self)
            o <- self$options; res <- self$results
            if (is.null(o$dep) || length(o$covs) == 0 || is.null(o$origin) || is.null(o$dest)) {
                sp_empty(res, xl("<p>Select the flow, at least one covariate, the origin and the destination to begin.</p>"))
                return()
            }
            if ((isTRUE(o$feOrigTime) || isTRUE(o$feDestTime) || isTRUE(o$feTime)) && is.null(o$timeVar))
                jmvcore::reject(xl("Select the period variable for fixed effects that involve time."), code = "")
            vars <- unique(c(o$dep, o$covs, o$origin, o$dest, o$timeVar))
            df <- self$data[, vars, drop = FALSE]
            keep <- stats::complete.cases(df); n_drop <- sum(!keep); df <- df[keep, , drop = FALSE]
            n <- nrow(df)
            if (n < 20) jmvcore::reject(xl("Fewer than 20 complete observations."), code = "")
            y <- sp_num(df[[o$dep]])
            if (any(y < 0)) jmvcore::reject(xl("The flow must not be negative (zero flows are fine)."), code = "")
            if (all(y == 0)) jmvcore::reject(xl("All flows are zero."), code = "")
            dz <- sp_guard(sp_design(df, o$covs, NULL))
            X <- dz$X[, -1, drop = FALSE]
            g_o <- as.integer(factor(as.character(df[[o$origin]]))); g_d <- as.integer(factor(as.character(df[[o$dest]])))
            g_t <- if (!is.null(o$timeVar)) as.integer(factor(as.character(df[[o$timeVar]]))) else NULL
            pair <- as.integer(factor(paste(g_o, g_d, sep = "|")))
            dup <- anyDuplicated(if (is.null(g_t)) paste(g_o, g_d) else paste(g_o, g_d, g_t)) > 0
            fe <- list()
            if (isTRUE(o$feOrigin)) fe[[length(fe) + 1]] <- g_o
            if (isTRUE(o$feDest)) fe[[length(fe) + 1]] <- g_d
            if (isTRUE(o$fePair)) fe[[length(fe) + 1]] <- pair
            if (isTRUE(o$feOrigTime)) fe[[length(fe) + 1]] <- as.integer(factor(paste(g_o, g_t)))
            if (isTRUE(o$feDestTime)) fe[[length(fe) + 1]] <- as.integer(factor(paste(g_d, g_t)))
            if (isTRUE(o$feTime)) fe[[length(fe) + 1]] <- g_t
            fl <- private$.feLabels()
            cl <- switch(o$cluster, robust = NULL, origin = list(g_o), dest = list(g_d), pair = list(pair), twoway = list(g_o, g_d))
            tick <- function() private$.checkpoint(FALSE)
            fit <- sp_guard(sp_ppml(y, X, fe, cl, tick = tick))

            sp_notice_dropped(self, n_drop)
            size <- jmvcore::format(xl("{n} observations; {used} used."), n = n, used = fit$n)
            fes <- if (length(fl)) jmvcore::format(xl("Fixed effects: {list}."), list = paste(fl, collapse = ", "))
                   else xl("No fixed effects (a constant is included).")
            errors <- switch(o$cluster, robust = xl("Standard errors are heteroskedasticity-robust."), origin = xl("Standard errors are clustered by origin."),
                             dest = xl("Standard errors are clustered by destination."), pair = xl("Standard errors are clustered by origin-destination pair."),
                             twoway = xl("Standard errors are two-way clustered by origin and destination."))
            sp_notice(self, ".gravity", paste(size, fes, errors))
            if (fit$dropped > 0) sp_notice(self, ".separation", jmvcore::format(xl("{n} observations were dropped because their fixed-effect group has only zero flows."), n = fit$dropped))
            if (dup && o$cluster == "pair") sp_notice(self, ".pairs", xl("Some origin-destination pairs appear in several rows (several periods), which is what clustering by pair is for."))
            if (!fit$converged) sp_notice(self, ".converge", xl("The estimation did not converge in 100 iterations; check for separation or extreme values."), "strong")
            if (!is.null(fit$nclusters) && min(fit$nclusters) < 10) sp_notice(self, ".fewclusters", xl("Fewer than 10 clusters; the clustered standard errors are unreliable."), "warning")

            q <- stats::qnorm(1 - (1 - o$level / 100) / 2)
            tb <- res$coef; tb$deleteRows()
            for (i in seq_len(nrow(fit$coef))) {
                b <- fit$coef$est[i]; se <- fit$coef$se[i]; z <- b / se
                tb$addRow(rowKey = i, values = list(term = fit$coef$term[i], est = b, se = se, z = z, p = 2 * stats::pnorm(-abs(z)), lo = b - q * se, hi = b + q * se, pct = 100 * (exp(b) - 1)))
            }
            tb$setNote("n", xl("Poisson pseudo maximum likelihood on the flow in levels (zeros are kept). For a covariate in logs the coefficient is an elasticity; for a dummy or a level covariate exp(b) - 1 is the proportional change in the expected flow (last column)."))

            ft <- res$fit
            set <- function(k, v) ft$setRow(rowKey = k, values = list(value = v))
            set("n", fit$n); set("ll", fit$ll); set("dev", fit$deviance); set("r2", fit$pr2)
            for (i in seq_along(fit$nfe)) set(paste0("fe", i), fit$nfe[i])
            if (!is.null(fit$nclusters)) set("cl", min(fit$nclusters))
            set("it", fit$iterations)
        }
    )
)
if (!exists("xl", mode = "function")) xl <- function(text) text   # translator; defined in common.R inside the module
