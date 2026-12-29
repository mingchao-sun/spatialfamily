# jamovi analysis class: spatial regression (maximum likelihood).

# Regressor matrix: intercept, then the covariates (factors as dummies). `lag` marks the columns that get a spatial lag.
# lag_factors = TRUE (spatial regression): a factor in the first box gets a spatial lag of each of its dummies,
# "W:<factor> (<level>)". The panel and gravity analyses keep lag_factors = FALSE.
sp_design <- function(df, covs, nolag, lag_factors = FALSE) {
    vars <- c(covs, nolag)
    if (length(vars) == 0) stop(xl("Select at least one covariate."), call. = FALSE)
    both <- intersect(covs, nolag)
    if (length(both)) stop(xl("A variable cannot be in both covariate boxes."), call. = FALSE)
    cols <- list(`(Intercept)` = rep(1, nrow(df))); lag <- logical(0); src <- character(0)
    for (v in vars) {
        x <- df[[v]]
        if (is.factor(x)) {
            x <- droplevels(x)
            if (nlevels(x) < 2) stop(sprintf(xl("The covariate '%s' has fewer than two levels."), v), call. = FALSE)
            mm <- stats::model.matrix(~x)[, -1, drop = FALSE]
            for (j in seq_len(ncol(mm))) { nm <- paste0(v, " (", levels(x)[j + 1], ")"); cols[[nm]] <- mm[, j]; lag[nm] <- lag_factors && v %in% covs; src[nm] <- v }
        } else {
            x <- as.numeric(x)
            if (stats::sd(x) == 0) stop(sprintf(xl("The covariate '%s' has no variation."), v), call. = FALSE)
            cols[[v]] <- x; lag[v] <- v %in% covs; src[v] <- v
        }
    }
    X <- do.call(cbind, cols); colnames(X) <- names(cols)
    list(X = X, lagcols = which(c(FALSE, lag)), src = c(NA, src))
}

# Table note of the effects of SAR, SDM and SAC (and of the spatial panel SAR and SDM), from sp_effects().
sp_effects_note <- function(e) {
    if (is.null(e$se)) return(xl("Average effects (LeSage and Pace, 2009); point estimates only, because the covariance matrix could not be computed."))
    if (identical(e$method, "draws"))
        return(jmvcore::format(xl("Average effects (LeSage and Pace, 2009). Standard errors and z by the delta method. Lower and upper limits: percentiles of {n} simulated effects (draws of rho and the coefficients from their estimated normal distribution); p: twice the smaller share of simulated effects on either side of zero. Near the cutoff z and p may disagree because the simulated effects can be skewed; the limits and p are the ones to use."), n = sp_count(e$nsim)))
    xl("Average effects (LeSage and Pace, 2009). Standard errors, limits and p-values by the delta method (normal distribution, no simulations).")
}

sregClass <- R6::R6Class(
    "sregClass",
    inherit = sregBase,
    private = list(

        .init = function() {
            sp_tr_set(self)
            o <- self$options; res <- self$results
            sp_ci_title(res$coef, o$level)
            sp_ci_title(res$effectsTable, o$level)
            ft <- res$fit
            rows <- c(n = xl("Observations"), ll = xl("Log-likelihood"), aic = "AIC", bic = "BIC", sigma = xl("Residual standard deviation"),
                      r2 = xl("Pseudo R-squared (squared correlation of y and fitted)"))
            if (!o$model %in% c("ols", "slx")) rows <- c(rows, lr = xl("Likelihood ratio test against OLS"))
            if (o$model %in% c("sdm", "sdem")) rows <- c(rows, lrslx = xl("Likelihood ratio test against SLX"))
            for (k in names(rows)) ft$addRow(rowKey = k, values = list(item = rows[[k]]))
            if (isTRUE(o$diag)) { lt <- res$lmTests; lab <- sp_lm_labels(); for (i in seq_along(lab)) lt$addRow(rowKey = i, values = list(test = lab[i])) }
            if (isTRUE(o$compare)) {
                cm <- res$compareTable
                labs <- c(ols = "OLS", slx = "SLX", sar = "SAR", sem = "SEM", sdm = "SDM", sdem = "SDEM", sac = "SAC")
                for (m in names(labs)) cm$addRow(rowKey = m, values = list(model = labs[[m]]))
            }
        },

        .run = function() {
            on.exit(try(sp_na_cells(self$results), silent = TRUE), add = TRUE)   # numeric NA cells shown blank, not "NaN"
            sp_tr_set(self)
            o <- self$options; res <- self$results
            if (is.null(o$dep) || length(c(o$covs, o$noLag)) == 0 || !sp_ready(o)) {
                sp_empty(res, sp_ready_msg(o,
                    coords = xl("Select a dependent variable and at least one covariate, and select the two coordinate variables (X / longitude and Y / latitude) under <i>Spatial Weights</i> to begin."),
                    file = xl("Select a dependent variable and at least one covariate, and select the unit ID variable and the weights file under <i>Spatial Weights</i> to begin.")))
                return()
            }
            model <- o$model
            sp <- sp_guard(sp_sample(self$data, c(o$dep, o$covs, o$noLag), o))
            df <- sp$df; n <- nrow(df)
            wt <- sp_guard(sp_weights(df, o))
            y <- sp_num(df[[o$dep]])
            if (stats::sd(y) == 0) jmvcore::reject(xl("The dependent variable has no variation."), code = "")
            dz <- sp_guard(sp_design(df, o$covs, o$noLag, lag_factors = TRUE))
            X <- dz$X
            if (qr(X)$rank < ncol(X)) jmvcore::reject(xl("The covariates are collinear; remove a redundant variable."), code = "")
            W <- wt$W
            sm <- sp_weights_notices(self, wt, sp$n_drop)
            sp_coord_notices(self, df, o)
            if (sm$islands > 0 && model %in% c("sar", "sdm", "sac", "sem", "sdem"))
                sp_notice(self, ".islandsmodel", xl("Units without neighbours are in the sample; the spatial terms are not identified for them."), "warning")

            tick <- function() private$.checkpoint(FALSE)
            ldeng <- NULL
            if (model %in% c("sar", "sem", "sdm", "sdem", "sac") || isTRUE(o$compare))
                ldeng <- sp_guard(sp_logdet_engine(W, wt$rowstd))
            fit <- sp_guard(sp_sreg(y, X, W, model, dz$lagcols, wt$rowstd, ldeng = ldeng))
            if (isFALSE(fit$vcov_ok)) sp_notice(self, ".vcov", xl("The covariance matrix could not be computed (the information matrix is not positive definite, for example when an estimate is at the edge of its admissible range); standard errors are missing."), "warning")
            if (isTRUE(fit$hit_bound)) sp_notice(self, ".bound", xl("A spatial parameter is at the edge of its admissible range; check the weights."), "warning")
            if (!is.null(fit$ldmethod)) sp_notice(self, ".ml", paste(if (identical(fit$ldmethod, "eigenvalues")) xl("Maximum likelihood; the log-determinant is computed from eigenvalues.")
                else xl("Maximum likelihood; the log-determinant is computed exactly by a sparse LU decomposition at every evaluation."),
                xl("Standard errors are from the analytic observed information matrix of the full log-likelihood.")))

            # ---- coefficients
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
            note <- if (identical(fit$stat_name, "t")) xl("Dependent variable: {dep}; {n} observations. The statistic is t (ordinary least squares standard errors).")
                    else xl("Dependent variable: {dep}; {n} observations. The statistic is z (asymptotic).")
            tb$setNote("n", jmvcore::format(note, dep = o$dep, n = n))

            # ---- fit
            ll <- fit$ll; k <- fit$k
            r2 <- stats::cor(y, fit$fitted)^2
            ft <- res$fit
            setf <- function(key, v, p = NULL) ft$setRow(rowKey = key, values = list(value = v, p = if (is.null(p)) NA else p))
            setf("n", n); setf("ll", ll); setf("aic", -2 * ll + 2 * k); setf("bic", -2 * ll + k * log(n))
            setf("sigma", fit$sigma); setf("r2", r2)
            if (!is.null(fit$lr)) {
                ft$setRow(rowKey = "lr", values = list(item = jmvcore::format(xl("Likelihood ratio test against OLS (chi-squared, {df} df)"), df = as.integer(fit$lr_df)), value = fit$lr, p = fit$lr_p))
                if (!is.null(fit$lr_slx))
                    ft$setRow(rowKey = "lrslx", values = list(item = jmvcore::format(xl("Likelihood ratio test against SLX (chi-squared, {df} df)"), df = as.integer(fit$lr_slx_df)), value = fit$lr_slx, p = fit$lr_slx_p))
                ft$setNote("lr", if (!is.null(fit$lr_slx))
                    xl("Against OLS: OLS on the covariates without spatial lags (df = the spatial parameter plus the lagged covariates). Against SLX: OLS on the covariates and their spatial lags (df = the spatial parameter).")
                    else xl("Against OLS: OLS on the same covariates (df = the number of spatial parameters)."))
            }

            # ---- LM diagnostics
            if (isTRUE(o$diag)) {
                lt <- res$lmTests
                for (i in seq_len(nrow(fit$diag))) lt$setRow(rowKey = i, values = list(stat = fit$diag$stat[i], df = fit$diag$df[i], p = fit$diag$p[i]))
                lt$setNote("n", xl("Tests on the residuals of the OLS regression of the dependent variable on the covariates (no spatial lags)."))
            }

            # ---- effects
            if (isTRUE(o$effects)) {
                et <- res$effectsTable; et$deleteRows()
                ev <- private$.effects(fit, dz, W, o)
                if (is.null(ev)) {
                    et$setNote("n", xl("Direct, indirect and total effects are defined for models with a spatial lag (SAR, SDM, SAC) or spatially lagged covariates (SLX, SDEM)."))
                } else {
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

            # ---- remaining spatial dependence: Moran's I of the residuals after OLS and SLX; after SAR and SEM a likelihood
            # ratio test against SAC; none after SDM, SDEM and SAC. (Moran's I of the residuals of a model estimated by
            # maximum likelihood is not a valid test: it rejects almost always after a correct SEM and almost never after
            # a correct SAR.)
            if (isTRUE(o$moranRes)) {
                mt <- res$moranTable
                for (cl in c("exp", "z")) mt$getColumn(cl)$setVisible(model %in% c("ols", "slx"))     # Moran's I only
                mt$getColumn("df")$setVisible(model %in% c("sar", "sem"))                            # likelihood ratio only
                if (model %in% c("ols", "slx")) {
                    mr <- sp_moran(fit$resid, W, "randomisation", "two.sided")
                    mt$addRow(rowKey = "moran", values = list(test = xl("Moran's I of the residuals"), stat = mr$stat, exp = mr$expect, z = mr$z, p = mr$p))
                    mt$setNote("n", xl("Moran's I of the least squares residuals with its moments under randomisation (two-sided). A small p-value means that spatial dependence remains in the residuals."))
                } else if (model %in% c("sar", "sem")) {
                    tick()
                    rm <- sp_guard(sp_remaining(fit, y, X, W))
                    lab <- if (model == "sar") xl("Spatial error dependence (SAR against SAC)") else xl("Spatial lag dependence (SEM against SAC)")
                    mt$addRow(rowKey = "lr", values = list(test = lab, stat = rm$lr, df = 1L, p = rm$p))
                    mt$setNote("n", if (model == "sar")
                        xl("Likelihood ratio test (chi-squared, 1 df) of lambda = 0 in the spatial lag + error model (SAC) with the same covariates and weights. A small p-value means that spatial error dependence remains after the spatial lag.")
                        else xl("Likelihood ratio test (chi-squared, 1 df) of rho = 0 in the spatial lag + error model (SAC) with the same covariates and weights. A small p-value means that spatial lag dependence remains after the spatial error."))
                    if (isTRUE(rm$hit_bound)) mt$setNote("bound", xl("The SAC estimate behind this test is at the edge of the admissible range; the maximum may lie beyond it, so the statistic may be too small."))
                } else {
                    mt$setNote("n", jmvcore::format(xl("No test is shown after the {model} model: Moran's I of the residuals of a model estimated by maximum likelihood is not a valid test, and the module has no other test for this model."), model = toupper(model)))
                }
            }

            # ---- comparison
            if (isTRUE(o$compare)) {
                cm <- res$compareTable
                for (m in c("ols", "slx", "sar", "sem", "sdm", "sdem", "sac")) {
                    tick()
                    f <- tryCatch(sp_sreg(y, X, W, m, dz$lagcols, wt$rowstd, ldeng = ldeng), error = function(e) NULL)
                    if (is.null(f)) next
                    vals <- list(rho = f$rho, lambda = f$lambda, ll = f$ll, k = f$k, aic = -2 * f$ll + 2 * f$k, bic = -2 * f$ll + f$k * log(n))
                    vals <- vals[!vapply(vals, function(x) length(x) != 1L || (is.numeric(x) && is.na(x)), logical(1))]
                    cm$setRow(rowKey = m, values = vals)
                }
                cm$setNote("n", xl("All models use the same weights and covariates; SLX, SDM and SDEM lag the covariates in the first box. A lower AIC or BIC is better."))
            }

            rn <- rownames(df)
            if (isTRUE(o$saveFitted) && res$saveFitted$isNotFilled()) { res$saveFitted$setRowNums(rn); res$saveFitted$setValues(as.numeric(fit$fitted)) }
            if (isTRUE(o$saveResid) && res$saveResid$isNotFilled()) { res$saveResid$setRowNums(rn); res$saveResid$setValues(as.numeric(fit$resid)) }
        },

        # Average direct / indirect / total effects; NULL when the model has none.
        .effects = function(fit, dz, W, o) {
            m <- fit$model
            if (!m %in% c("slx", "sar", "sdm", "sdem", "sac")) return(NULL)
            p0 <- ncol(dz$X); nm0 <- colnames(dz$X)
            cols <- 2:p0                                         # all but the intercept
            tpos <- match(cols, dz$lagcols)                      # position among the lagged columns, NA when not lagged
            vars <- data.frame(b = cols, t = ifelse(is.na(tpos), NA, p0 + tpos))
            if (m %in% c("sar", "sdm", "sac")) {
                if (m == "sar" || m == "sac") vars$t <- NA
                if (m == "sac") vars$t <- NA
                e <- sp_effects(fit, vars, W, nsim = o$nsim, seed = o$seed, level = o$level / 100)
                return(list(est = e$est, se = e$se, lo = e$lo, hi = e$hi, p = e$p, names = nm0[cols], discarded = e$discarded, note = sp_effects_note(e)))
            }
            # SLX / SDEM: linear in the coefficients. W enters only through W X theta, so with c = 1'W1/n (the mean row
            # sum of W; diag W = 0): direct = b, indirect = c theta, total = b + c theta (LeSage and Pace, 2009, Ch. 2.7).
            cW <- mean(Matrix::rowSums(W))
            V <- fit$vcov
            est <- matrix(NA_real_, nrow(vars), 3); se <- est
            B <- fit$beta
            for (i in seq_len(nrow(vars))) {
                b <- vars$b[i]; t <- vars$t[i]
                th <- if (is.na(t)) 0 else B[t]
                est[i, ] <- c(B[b], cW * th, B[b] + cW * th)
                if (isTRUE(fit$vcov_ok) || m == "slx") {
                    vb <- if (m == "slx") V[b, b] else V[nm0[b], nm0[b]]
                    if (is.na(t)) { se[i, ] <- c(sqrt(vb), NA, sqrt(vb)) }
                    else {
                        nmt <- fit$pnames[t]
                        vt <- if (m == "slx") V[t, t] else V[nmt, nmt]
                        cv <- if (m == "slx") V[b, t] else V[nm0[b], nmt]
                        se[i, ] <- c(sqrt(vb), cW * sqrt(vt), sqrt(vb + cW^2 * vt + 2 * cW * cv))
                    }
                }
            }
            # limits and p-values: t with the residual degrees of freedom for SLX (as in the coefficients table), normal for SDEM
            a <- (1 - o$level / 100) / 2
            q <- if (m == "slx") stats::qt(1 - a, fit$dfres) else stats::qnorm(1 - a)
            pv <- if (m == "slx") 2 * stats::pt(-abs(est / se), fit$dfres) else 2 * stats::pnorm(-abs(est / se))
            list(est = est, se = se, lo = est - q * se, hi = est + q * se, p = pv, names = nm0[cols],
                 note = jmvcore::format(xl("Direct = own coefficient, indirect = c times the coefficient of the spatially lagged covariate, with c = {c} (the mean row sum of W), total = their sum."), c = sp_fmt(cW, 4)))
        }
    )
)
if (!exists("xl", mode = "function")) xl <- function(text) text   # translator; defined in common.R inside the module
