# jamovi analysis class: spatial panel regression (maximum likelihood, fixed effects by the within transformation).

# Balanced panel from the long data: complete cases, units observed in every period, rows ordered by period then unit.
sp_panel_data <- function(df, unit, time) {
    u <- as.character(df[[unit]]); tt <- df[[time]]
    tl <- if (is.factor(tt)) levels(droplevels(tt)) else as.character(sort(unique(tt)))
    tc <- as.character(tt)
    if (anyDuplicated(paste(u, tc))) stop(xl("A unit appears more than once in the same period; the data need one row per unit and period."), call. = FALSE)
    T <- length(tl)
    if (T < 2) stop(xl("The panel needs at least two time periods."), call. = FALSE)
    cnt <- table(u)
    keep_u <- names(cnt)[cnt == T]
    n_unit_drop <- length(cnt) - length(keep_u)
    if (length(keep_u) < 10) stop(xl("Fewer than 10 units are observed in every period."), call. = FALSE)
    uu <- as.character(sort(if (is.numeric(df[[unit]])) as.numeric(keep_u) else keep_u))
    keep <- u %in% keep_u
    df <- df[keep, , drop = FALSE]; u <- u[keep]; tc <- tc[keep]
    ord <- order(match(tc, tl), match(u, uu))
    list(df = df[ord, , drop = FALSE], units = uu, times = tl, N = length(uu), T = T, n_unit_drop = n_unit_drop, n_obs_drop = sum(!keep))
}

spanClass <- R6::R6Class(
    "spanClass",
    inherit = spanBase,
    private = list(

        .init = function() {
            sp_tr_set(self)
            o <- self$options; res <- self$results
            sp_ci_title(res$coef, o$level)
            sp_ci_title(res$effectsTable, o$level)
            rows <- c(N = xl("Units"), T = xl("Periods"), n = xl("Observations"), ll = xl("Log-likelihood (within-transformed data)"), aic = "AIC", bic = "BIC",
                      sigma = xl("Residual standard deviation"), r2 = xl("R-squared of the transformed model"))
            # SDM and SDEM: the model without the spatial parameter still has the lagged covariates, so the test is against SLX
            if (o$model %in% c("sar", "sem")) rows <- c(rows, lr = sprintf(xl("Likelihood ratio test against the non-spatial model (%d df)"), 1))
            if (o$model %in% c("sdm", "sdem")) rows <- c(rows, lr = jmvcore::format(xl("Likelihood ratio test against the panel SLX model ({df} df)"), df = 1L))
            for (k in names(rows)) res$fit$addRow(rowKey = k, values = list(item = rows[[k]]))
        },

        .run = function() {
            on.exit(try(sp_na_cells(self$results), silent = TRUE), add = TRUE)   # numeric NA cells shown blank, not "NaN"
            sp_tr_set(self)
            o <- self$options; res <- self$results
            if (is.null(o$dep) || length(c(o$covs, o$noLag)) == 0 || is.null(o$timeVar) || is.null(o$idVar) || !sp_ready(o)) {
                sp_empty(res, sp_ready_msg(o,
                    coords = xl("Select a dependent variable, covariates, the unit ID and the time period, and select the two coordinate variables (X / longitude and Y / latitude) under <i>Spatial Weights</i> to begin."),
                    file = xl("Select a dependent variable, covariates, the unit ID and the time period, and select the weights file under <i>Spatial Weights</i> to begin.")))
                return()
            }
            model <- o$model; eff <- o$panelEffects
            if (model %in% c("slx", "sdm", "sdem") && length(o$covs) == 0)
                jmvcore::reject(xl("Put at least one numeric covariate in the first covariate box to lag it."), code = "")
            sp <- sp_guard(sp_sample(self$data, c(o$dep, o$covs, o$noLag, o$timeVar), o))
            pd <- sp_guard(sp_panel_data(sp$df, o$idVar, o$timeVar))
            df <- pd$df; N <- pd$N; T <- pd$T
            # weights for the N units (one row per unit, in the order of pd$units)
            first <- df[match(pd$units, as.character(df[[o$idVar]])), , drop = FALSE]
            wt <- sp_guard(sp_weights(first, o))
            W <- wt$W
            dz <- sp_guard(sp_design(df, o$covs, o$noLag))
            X <- dz$X[, -1, drop = FALSE]; lagcols <- dz$lagcols - 1
            fac <- o$covs[vapply(o$covs, function(v) is.factor(df[[v]]), logical(1))]
            if (length(fac) && model %in% c("slx", "sdm", "sdem"))
                sp_notice(self, ".faclag", jmvcore::format(xl("Factors are not lagged in the panel analysis: {vars} enter(s) without a spatial lag."), vars = paste(fac, collapse = ", ")), "warning")
            y <- sp_num(df[[o$dep]])

            sm <- sp_weights_notices(self, wt, 0)
            sp_notice(self, ".panel", jmvcore::format(xl("Balanced panel: {units} units x {periods} periods = {n} observations."), units = N, periods = T, n = N * T))
            if (pd$n_unit_drop > 0 || sp$n_drop > 0)
                sp_notice(self, ".paneldrop", jmvcore::format(xl("{units} unit(s) not observed in every period and {rows} row(s) with missing values were dropped."), units = pd$n_unit_drop, rows = sp$n_drop))
            fit <- sp_guard(sp_panel_fit(y, X, W, N, T, model, eff, lagcols, wt$rowstd))
            if (isFALSE(fit$vcov_ok)) sp_notice(self, ".vcov", xl("The covariance matrix could not be computed; standard errors are missing."), "warning")
            if (isTRUE(fit$hit_bound)) sp_notice(self, ".bound", xl("A spatial parameter is at the edge of its admissible range; check the weights."), "warning")
            sp_notice(self, ".ml", paste(
                switch(eff, individual = xl("Unit fixed effects."), time = xl("Time fixed effects."), twoway = xl("Unit and time fixed effects."), none = xl("Pooled model with a constant.")),
                xl("Maximum likelihood (Elhorst, 2014); the spatial lags are computed before the within transformation.")))

            cf <- fit$coef
            q <- if (identical(fit$stat_name, "t")) stats::qt(1 - (1 - o$level / 100) / 2, fit$dfres) else stats::qnorm(1 - (1 - o$level / 100) / 2)
            ord <- c(which(!cf$term %in% c("rho", "lambda")), which(cf$term %in% c("rho", "lambda")))
            lab <- c(rho = xl("rho (spatial lag of y)"), lambda = xl("lambda (spatial error)"))
            tb <- res$coef; tb$deleteRows()
            for (i in ord) {
                t <- cf$term[i]
                tb$addRow(rowKey = t, values = list(term = if (t %in% names(lab)) lab[[t]] else t, est = cf$est[i], se = cf$se[i], z = cf$z[i], p = cf$p[i],
                                                    lo = cf$est[i] - q * cf$se[i], hi = cf$est[i] + q * cf$se[i]))
            }
            note <- if (identical(fit$stat_name, "t")) xl("Dependent variable: {dep}. The statistic is t (degrees of freedom net of the fixed effects).")
                    else xl("Dependent variable: {dep}. The statistic is z (asymptotic).")
            tb$setNote("n", jmvcore::format(note, dep = o$dep))

            nobs <- N * T; ll <- fit$ll; k <- fit$k
            ft <- res$fit
            setf <- function(key, v, p = NULL) ft$setRow(rowKey = key, values = list(value = v, p = if (is.null(p)) NA else p))
            setf("N", N); setf("T", T); setf("n", nobs); setf("ll", ll); setf("aic", -2 * ll + 2 * k); setf("bic", -2 * ll + k * log(nobs))
            setf("sigma", fit$sigma); setf("r2", fit$r2w)
            if (!is.null(fit$lr)) setf("lr", fit$lr, fit$lr_p)

            if (isTRUE(o$showEffects)) {
                et <- res$effectsTable; et$deleteRows()
                ev <- private$.effects(fit, X, lagcols, W, o)
                if (is.null(ev)) et$setNote("n", xl("Effects are defined for models with a spatial lag of y (SAR, SDM) or spatially lagged covariates (SLX, SDEM)."))
                else {
                    na <- function(x, v, j) if (is.null(x)) NA_real_ else x[v, j]
                    et$getColumn("z")$setTitle(if (model == "slx") "t" else "z")
                    for (v in seq_len(nrow(ev$est))) for (j in 1:3) {
                        kind <- c(xl("Direct"), xl("Indirect"), xl("Total"))[j]
                        et$addRow(rowKey = paste(v, kind), values = list(term = ev$names[v], kind = kind, est = ev$est[v, j], se = na(ev$se, v, j),
                                                                       z = ev$est[v, j] / na(ev$se, v, j), p = na(ev$p, v, j), lo = na(ev$lo, v, j), hi = na(ev$hi, v, j)))
                    }
                    et$setNote("n", ev$note)
                    if (isTRUE(ev$discarded > 0.01 * o$nsim))
                        sp_notice(self, ".draws", jmvcore::format(xl("{discarded} of {n} simulated values of rho ({pct}%) fell outside the admissible interval ({lower}, {upper}) and were discarded; the limits and p-values of the effects use the other {used}."),
                                                          discarded = sp_count(ev$discarded), n = sp_count(o$nsim), pct = sprintf("%.1f", 100 * ev$discarded / o$nsim), lower = sp_fmt(fit$bounds[1], 4),
                                                          upper = sp_fmt(fit$bounds[2], 4), used = sp_count(o$nsim - ev$discarded)), "warning")
                }
            }
        },

        .effects = function(fit, X, lagcols, W, o) {
            m <- fit$model
            if (!m %in% c("slx", "sar", "sdm", "sdem")) return(NULL)
            shift <- if (fit$effects == "none") 1 else 0
            nX <- ncol(X); cols <- (1 + shift):(nX + shift)
            tpos <- match(cols - shift, lagcols)
            vars <- data.frame(b = cols, t = ifelse(is.na(tpos), NA, nX + shift + tpos))
            if (m %in% c("sar", "sdm")) {
                if (m == "sar") vars$t <- NA
                e <- sp_effects(fit, vars, W, nsim = o$nsim, seed = o$seed, level = o$level / 100)
                return(list(est = e$est, se = e$se, lo = e$lo, hi = e$hi, p = e$p, names = fit$pnames[cols], discarded = e$discarded, note = sp_effects_note(e)))
            }
            # SLX / SDEM: indirect = c theta with c = 1'W1/N, the mean row sum of the N x N weights (as in the cross-section)
            cW <- mean(Matrix::rowSums(W))
            V <- fit$vcov; B <- fit$beta
            ix <- function(i) if (is.null(rownames(V))) i else fit$pnames[i]       # the ML covariance also holds lambda and sigma2
            est <- matrix(NA_real_, nrow(vars), 3); se <- est
            for (i in seq_len(nrow(vars))) {
                b <- vars$b[i]; t <- vars$t[i]; th <- if (is.na(t)) 0 else B[t]
                est[i, ] <- c(B[b], cW * th, B[b] + cW * th)
                vb <- V[ix(b), ix(b)]
                if (is.na(t)) se[i, ] <- c(sqrt(vb), NA, sqrt(vb))
                else se[i, ] <- c(sqrt(vb), cW * sqrt(V[ix(t), ix(t)]), sqrt(vb + cW^2 * V[ix(t), ix(t)] + 2 * cW * V[ix(b), ix(t)]))
            }
            # limits and p-values: t with the residual degrees of freedom for SLX (as in the coefficients table), normal for SDEM
            a <- (1 - o$level / 100) / 2
            q <- if (m == "slx") stats::qt(1 - a, fit$dfres) else stats::qnorm(1 - a)
            pv <- if (m == "slx") 2 * stats::pt(-abs(est / se), fit$dfres) else 2 * stats::pnorm(-abs(est / se))
            list(est = est, se = se, lo = est - q * se, hi = est + q * se, p = pv, names = fit$pnames[cols], note = jmvcore::format(xl("Direct = own coefficient, indirect = c times the coefficient of the spatially lagged covariate, with c = {c} (the mean row sum of W), total = their sum."), c = sp_fmt(cW, 4)))
        }
    )
)
if (!exists("xl", mode = "function")) xl <- function(text) text   # translator; defined in common.R inside the module
