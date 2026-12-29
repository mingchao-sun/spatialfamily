if (!exists("xl", mode = "function")) xl <- function(text) text   # translator; defined in common.R inside the module
# Spatial regression by maximum likelihood (Ord, 1975; Anselin, 1988). Base R and Matrix only.
#
# General form:  y = rho W y + X b + u,  u = lambda W u + e,  e ~ N(0, s2 I)
#   ols  rho = 0, lambda = 0          slx   OLS on [X, WX]
#   sar  rho free                     sdm   rho free, X replaced by [X, WX]
#   sem  lambda free                  sdem  lambda free, X replaced by [X, WX]
#   sac  rho and lambda free (same W)
# The concentrated log-likelihood is maximised over (rho, lambda); standard errors come from the analytic observed
# information matrix of the full log-likelihood in (rho, lambda, b, s2).

# ------------------------------------------------------------ log-determinant --

# Returns list(ld = function(r), dld = function(r), d2ld = function(r), lo, hi, method, ev)
# dld and d2ld are the first and second derivatives of ld: dld(r) = -tr(G), d2ld(r) = -tr(G^2), G = W (I - r W)^-1.
sp_logdet_engine <- function(W, rowstd, eigen_max = 1500) {
    n <- nrow(W)
    if (n <= eigen_max) {
        ev <- eigen(as.matrix(W), only.values = TRUE)$values
        real <- Re(ev[abs(Im(ev)) < 1e-8])
        lo <- if (any(real < 0)) 1 / min(real) else -1
        hi <- if (any(real > 0)) 1 / max(real) else 1
        eps <- 1e-4
        list(ld = function(r) sum(log(Mod(1 - r * ev))),
             dld = function(r) sum(Re(-ev / (1 - r * ev))),
             d2ld = function(r) sum(Re(-ev^2 / (1 - r * ev)^2)),
             lo = lo + eps * abs(lo), hi = hi - eps * abs(hi), method = "eigenvalues", ev = ev, rs = rowstd)
    } else {
        if (!rowstd) stop(xl("With more than 1500 units the spatial regression needs row-standardised weights (style W)."), call. = FALSE)
        lo <- -0.99; hi <- 0.99
        gr <- seq(lo, hi, length.out = 81)
        I <- Matrix::Diagonal(n)
        ld <- vapply(gr, function(r) as.numeric(Matrix::determinant(I - r * W, logarithm = TRUE)$modulus), 0)
        f <- stats::splinefun(gr, ld, method = "natural")
        list(ld = function(r) f(r), dld = function(r) f(r, deriv = 1), d2ld = function(r) f(r, deriv = 2), lo = lo, hi = hi, method = "sparse LU grid + spline", ev = NULL, rs = rowstd)
    }
}

# ------------------------------------------------------------- OLS diagnostics --

sp_lm_labels <- function() c(xl("LM error"), xl("LM lag"), xl("Robust LM error"), xl("Robust LM lag"), "SARMA (LM)")

sp_lm_tests <- function(y, X, W) {
    n <- length(y)
    fit <- stats::lm.fit(X, y)
    u <- fit$residuals; b <- fit$coefficients
    s2 <- sum(u^2) / n
    Wy <- as.numeric(W %*% y); Wu <- as.numeric(W %*% u)
    Tr <- sum(W * Matrix::t(W)) + sum(W^2)
    WXb <- as.numeric(W %*% (X %*% b))
    # M WXb : residuals of WXb regressed on X
    MW <- stats::lm.fit(X, WXb)$residuals
    D <- sum(WXb * MW) / s2 + Tr              # = n * J
    a <- sum(u * Wu) / s2; l <- sum(u * Wy) / s2
    LMerr <- a^2 / Tr
    LMlag <- l^2 / D
    RLMerr <- (a - Tr / D * l)^2 / (Tr - Tr^2 / D)
    RLMlag <- (l - a)^2 / (D - Tr)
    SARMA <- LMerr + RLMlag
    data.frame(test = sp_lm_labels(),
               stat = c(LMerr, LMlag, RLMerr, RLMlag, SARMA), df = c(1, 1, 1, 1, 2),
               p = stats::pchisq(c(LMerr, LMlag, RLMerr, RLMlag, SARMA), c(1, 1, 1, 1, 2), lower.tail = FALSE),
               stringsAsFactors = FALSE)
}

# ------------------------------------------------------------------- the fit ----

# OLS / SLX: the usual least squares fit with the degrees-of-freedom corrected covariance. (X'X)^-1 comes from the QR
# decomposition of X with its columns scaled to unit length, so that covariates in very different units (prices in
# dollars next to shares) do not make it fail.
sp_sreg_ols <- function(y, X, pnames, ols, ll_ols, out) {
    n <- length(y); p <- ncol(X)
    s2_ols <- sum(ols$residuals^2) / n
    sc <- 1 / sqrt(colSums(X^2)); q <- qr(X * rep(sc, each = n))
    XtXi <- chol2inv(qr.R(q))[order(q$pivot), order(q$pivot), drop = FALSE] * outer(sc, sc)
    beta <- as.numeric(ols$coefficients)
    V <- XtXi * s2_ols * n / (n - p)        # usual OLS covariance (df-corrected)
    out$coef <- data.frame(term = pnames, est = beta, se = sqrt(diag(V)), stringsAsFactors = FALSE)
    out$vcov <- V; out$beta <- beta; out$rho <- NA_real_; out$lambda <- NA_real_
    out$fitted <- as.numeric(X %*% beta); out$resid <- y - out$fitted
    out$ll <- ll_ols; out$k <- p + 1; out$s2 <- s2_ols; out$dfres <- n - p; out$ldm <- NULL
    out$sigma <- sqrt(sum(ols$residuals^2) / (n - p))
    out$coef$z <- out$coef$est / out$coef$se
    out$coef$p <- 2 * stats::pt(-abs(out$coef$z), n - p)
    out$stat_name <- "t"
    out$ll_ols <- ll_ols
    out
}

# Concentrated log-likelihood over (rho, lambda) and its maximiser. Returns list(rho, lambda, conc), conc(rho, lam) -> list(ll, beta, s2, e).
sp_sreg_optim <- function(y, X, W, model, le, Wy) {
    n <- length(y)
    WX <- as.matrix(W %*% X); WWy <- as.numeric(W %*% Wy)
    useRho <- model %in% c("sar", "sdm", "sac"); useLam <- model %in% c("sem", "sdem", "sac")
    conc <- function(rho, lam) {
        yt <- y - rho * Wy
        if (lam != 0) { yt <- yt - lam * (Wy - rho * WWy); Xt <- X - lam * WX } else Xt <- X
        q <- qr(Xt)
        beta <- qr.coef(q, yt); e <- qr.resid(q, yt)
        s2 <- sum(e^2) / n
        ll <- (if (useRho) le$ld(rho) else 0) + (if (useLam) le$ld(lam) else 0) - n / 2 * (log(2 * pi * s2) + 1)
        list(ll = ll, beta = as.numeric(beta), s2 = s2, e = as.numeric(e))
    }
    lo <- le$lo; hi <- le$hi
    if (model %in% c("sar", "sdm")) {
        o <- stats::optimize(function(r) conc(r, 0)$ll, c(lo, hi), maximum = TRUE, tol = 1e-9)
        rho <- o$maximum; lam <- 0
    } else if (model %in% c("sem", "sdem")) {
        o <- stats::optimize(function(l) conc(0, l)$ll, c(lo, hi), maximum = TRUE, tol = 1e-9)
        lam <- o$maximum; rho <- 0
    } else {
        st1 <- stats::optimize(function(r) conc(r, 0)$ll, c(lo, hi), maximum = TRUE)$maximum
        st2 <- stats::optimize(function(l) conc(0, l)$ll, c(lo, hi), maximum = TRUE)$maximum
        best <- NULL
        for (st in list(c(st1, 0), c(0, st2), c(0.1, 0.1))) {
            r <- tryCatch(stats::optim(st, function(v) -conc(v[1], v[2])$ll, method = "L-BFGS-B", lower = rep(lo, 2), upper = rep(hi, 2),
                                       control = list(factr = 1e3, pgtol = 0)), error = function(e) NULL)
            if (!is.null(r) && (is.null(best) || r$value < best$value)) best <- r
        }
        if (is.null(best)) stop(xl("The spatial lag + error model did not converge."), call. = FALSE)
        rho <- best$par[1]; lam <- best$par[2]
    }
    list(rho = rho, lambda = lam, conc = conc, WX = WX, useRho = useRho, useLam = useLam)
}

# Covariance of (rho, lambda, beta, sigma2): the inverse of the analytic observed information matrix of the full
# log-likelihood. With A = I - rho W, B = I - lambda W, r = A y - X b, e = B r:
#   I_rr = tr[(W A^-1)^2] + (BWy)'(BWy)/s2       I_ll = tr[(W B^-1)^2] + (Wr)'(Wr)/s2
#   I_rl = [(BWy)'(Wr) + e'W Wy]/s2              I_bb = (BX)'(BX)/s2
#   I_br = (BX)'(BWy)/s2                         I_bl = [(BX)'(Wr) + (WX)'e]/s2
#   I_ss = -n/(2 s2^2) + e'e/s2^3                I_ts = -e'(de/dt)/s2^2, de/drho = -BWy, de/dlambda = -Wr, de/db = -BX
# tr[(W A^-1)^2] = -d2ld(rho). The matrix is inverted after scaling its rows and columns by 1/sqrt(I_jj), so the result
# does not depend on the units of y and X (a numerical Hessian with a fixed step fails when they are very large or small).
sp_sreg_vcov <- function(y, X, W, Wy, WX, le, pnames, rho, lam, beta, s2, useRho, useLam) {
    n <- length(y); p <- ncol(X)
    nm <- c(if (useRho) "rho", if (useLam) "lambda", pnames, "sigma2")
    nr <- useRho + useLam
    r <- y - rho * Wy - as.numeric(X %*% beta); Wr <- as.numeric(W %*% r)
    e <- if (lam != 0) r - lam * Wr else r
    BX <- if (lam != 0) X - lam * WX else X
    WWy <- if (useRho && useLam) as.numeric(W %*% Wy) else NULL
    BWy <- if (useRho && lam != 0) Wy - lam * WWy else Wy
    k <- length(nm); I <- matrix(0, k, k, dimnames = list(nm, nm)); ib <- pnames
    I[ib, ib] <- crossprod(BX) / s2
    I[ib, "sigma2"] <- I["sigma2", ib] <- crossprod(BX, e) / s2^2
    I["sigma2", "sigma2"] <- -n / (2 * s2^2) + sum(e^2) / s2^3
    if (useRho) {
        I["rho", "rho"] <- -le$d2ld(rho) + sum(BWy^2) / s2
        I[ib, "rho"] <- I["rho", ib] <- crossprod(BX, BWy) / s2
        I["rho", "sigma2"] <- I["sigma2", "rho"] <- sum(e * BWy) / s2^2
    }
    if (useLam) {
        I["lambda", "lambda"] <- -le$d2ld(lam) + sum(Wr^2) / s2
        I[ib, "lambda"] <- I["lambda", ib] <- (crossprod(BX, Wr) + crossprod(WX, e)) / s2
        I["lambda", "sigma2"] <- I["sigma2", "lambda"] <- sum(e * Wr) / s2^2
    }
    if (useRho && useLam) I["rho", "lambda"] <- I["lambda", "rho"] <- (sum(BWy * Wr) + sum(e * WWy)) / s2
    d <- 1 / sqrt(abs(diag(I)))
    Is <- I * outer(d, d)
    ok <- all(is.finite(Is)) && !is.null(tryCatch(chol(Is), error = function(e) NULL))     # positive definite
    V <- if (ok) tryCatch(solve(Is) * outer(d, d), error = function(e) NULL) else NULL
    ok <- !(is.null(V) || any(!is.finite(diag(V))) || any(diag(V) <= 0))
    if (!ok) V <- matrix(NA_real_, k, k)
    dimnames(V) <- list(nm, nm)
    list(V = V, ok = ok, est = c(if (useRho) rho, if (useLam) lam, beta, s2), nm = nm, nr = nr)
}

sp_sreg <- function(y, X, W, model = "sar", lagcols = NULL, rowstd = TRUE, eigen_max = 1500, ldeng = NULL, Wy = NULL, diag = TRUE) {
    n <- length(y)
    if (is.null(colnames(X))) colnames(X) <- paste0("x", seq_len(ncol(X)))
    pnames <- colnames(X)
    diag_plain <- if (diag) sp_lm_tests(y, X, W) else NULL          # the LM tests always refer to the plain OLS regression
    if (model %in% c("slx", "sdm", "sdem")) {
        if (length(lagcols) == 0) stop(xl("Select at least one numeric covariate to lag (a spatially lagged covariate WX)."), call. = FALSE)
        WXl <- as.matrix(W %*% X[, lagcols, drop = FALSE]); colnames(WXl) <- paste0("W:", pnames[lagcols])
        X <- cbind(X, WXl); pnames <- colnames(X)
    }
    if (qr(X)$rank < ncol(X)) stop(xl("The regressors are collinear (including the spatial lags); remove a covariate or change which covariates are lagged."), call. = FALSE)
    p <- ncol(X)
    ols <- stats::lm.fit(X, y)
    ll_ols <- -n / 2 * (log(2 * pi * (sum(ols$residuals^2) / n)) + 1)
    out <- list(n = n, pnames = pnames, model = model, X = X, ols = ols, y = y, diag = diag_plain)
    if (model %in% c("ols", "slx")) return(sp_sreg_ols(y, X, pnames, ols, ll_ols, out))
    # --- maximum likelihood
    le <- if (is.null(ldeng)) sp_logdet_engine(W, rowstd, eigen_max) else ldeng
    out$bounds <- c(le$lo, le$hi); out$ldmethod <- le$method; out$ldeng <- le
    if (is.null(Wy)) Wy <- as.numeric(W %*% y)          # panel models pass the transformed spatial lag of y
    op <- sp_sreg_optim(y, X, W, model, le, Wy)
    rho <- op$rho; lam <- op$lambda; useRho <- op$useRho; useLam <- op$useLam
    cc <- op$conc(rho, lam)
    beta <- cc$beta; s2 <- cc$s2
    lo <- le$lo; hi <- le$hi
    out$rho <- if (useRho) rho else NA_real_; out$lambda <- if (useLam) lam else NA_real_
    out$ll <- cc$ll; out$s2 <- s2; out$beta <- beta
    out$hit_bound <- (useRho && (rho - lo < 1e-3 * abs(lo) + 1e-6 || hi - rho < 1e-3 * abs(hi) + 1e-6)) ||
                     (useLam && (lam - lo < 1e-3 * abs(lo) + 1e-6 || hi - lam < 1e-3 * abs(hi) + 1e-6))
    cv <- sp_sreg_vcov(y, X, W, Wy, op$WX, le, pnames, rho, lam, beta, s2, useRho, useLam)
    out$vcov_ok <- cv$ok; out$vcov <- cv$V
    tab <- data.frame(term = cv$nm, est = cv$est, se = sqrt(diag(cv$V)), stringsAsFactors = FALSE)
    out$coef <- tab[tab$term != "sigma2", , drop = FALSE]
    out$coef$z <- out$coef$est / out$coef$se
    out$coef$p <- 2 * stats::pnorm(-abs(out$coef$z))
    out$stat_name <- "z"
    out$sigma <- sqrt(s2)
    out$k <- cv$nr + p + 1
    out$fitted <- as.numeric(X %*% beta) + (if (useRho) rho * Wy else 0)
    out$resid <- y - out$fitted
    out$ll_ols <- ll_ols; out$dfres <- n - p
    # likelihood ratio test of the spatial parameter(s) against OLS
    out$lr <- 2 * (out$ll - ll_ols); out$lr_df <- cv$nr
    out$lr_p <- stats::pchisq(out$lr, cv$nr, lower.tail = FALSE)
    out
}

# ----------------------------------------------------------- impact measures ---

# Traces of W^k, k = 0..K: exact from eigenvalues when available, Hutchinson estimate otherwise.
sp_traces <- function(W, ev = NULL, K = 60, probes = 40) {
    n <- nrow(W)
    if (!is.null(ev)) return(list(tr = vapply(0:K, function(k) Re(sum(ev^k)), 0), exact = TRUE))
    set.seed(1)
    V <- matrix(sample(c(-1, 1), n * probes, TRUE), n, probes)
    tr <- numeric(K + 1); P <- V
    tr[1] <- n
    for (k in seq_len(K)) { P <- as.matrix(W %*% P); tr[k + 1] <- mean(colSums(V * P)) }
    list(tr = tr, exact = FALSE)
}

# Average direct / indirect / total effects for the covariates (rows of `vars`: name, beta index, theta index or NA).
# `par` holds rho, beta (all columns of X).
sp_effects_point <- function(rho, beta, vars, W, ldeng, tr = NULL) {
    n <- nrow(W)
    I <- Matrix::Diagonal(n)
    A <- I - rho * W
    one <- rep(1, n)
    if (isTRUE(ldeng$rs)) { a <- b <- one } else {
        a <- as.numeric(Matrix::solve(A, one))
        b <- as.numeric(Matrix::solve(A, as.numeric(W %*% one)))
    }
    if (!is.null(ldeng$ev)) {
        ev <- ldeng$ev
        d0 <- Re(sum(1 / (1 - rho * ev))) / n
        d1 <- Re(sum(ev / (1 - rho * ev))) / n
    } else {
        K <- length(tr$tr) - 1
        pw <- rho^(0:K)
        d0 <- sum(pw * tr$tr) / n
        d1 <- sum(pw[1:K] * tr$tr[2:(K + 1)]) / n
    }
    m0 <- mean(a); m1 <- mean(b)
    if (isTRUE(ldeng$rs)) { m0 <- 1 / (1 - rho); m1 <- m0 }
    res <- lapply(seq_len(nrow(vars)), function(v) {
        bk <- beta[vars$b[v]]; th <- if (is.na(vars$t[v])) 0 else beta[vars$t[v]]
        dir <- bk * d0 + th * d1; tot <- bk * m0 + th * m1
        c(direct = dir, indirect = tot - dir, total = tot)
    })
    do.call(rbind, res)
}

# Simulated inference (draws from the asymptotic normal distribution of rho and beta).
sp_effects <- function(fit, vars, W, nsim = 500, seed = 1) {
    n <- nrow(W)
    tr <- if (is.null(fit$ldeng$ev)) sp_traces(W) else NULL
    est <- sp_effects_point(fit$rho, fit$beta, vars, W, fit$ldeng, tr)
    out <- list(est = est, se = NULL, sims = NULL)
    if (isTRUE(fit$vcov_ok) && nsim > 0) {
        nm <- c("rho", fit$pnames)
        mu <- c(fit$rho, fit$beta)
        V <- fit$vcov[nm, nm, drop = FALSE]
        set.seed(seed)
        ev <- eigen(V, symmetric = TRUE)
        L <- ev$vectors %*% diag(sqrt(pmax(ev$values, 0)), length(mu))
        draws <- 0; keep <- list()
        tries <- 0
        while (sum(vapply(keep, nrow, 1L)) < nsim && tries < 5) {
            Z <- matrix(stats::rnorm(length(mu) * nsim), nsim)
            D <- sweep(Z %*% t(L), 2, mu, "+")
            D <- D[D[, 1] > fit$bounds[1] & D[, 1] < fit$bounds[2], , drop = FALSE]
            keep[[length(keep) + 1]] <- D; tries <- tries + 1
        }
        D <- do.call(rbind, keep); D <- D[seq_len(min(nrow(D), nsim)), , drop = FALSE]
        sims <- lapply(seq_len(nrow(D)), function(s) sp_effects_point(D[s, 1], D[s, -1], vars, W, fit$ldeng, tr))
        arr <- simplify2array(sims)                      # vars x 3 x nsim
        out$se <- apply(arr, c(1, 2), stats::sd)
        out$nsim <- nrow(D)
    }
    out
}
