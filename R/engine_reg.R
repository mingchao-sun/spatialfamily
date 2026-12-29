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

# Returns list(ld = function(r), dld = function(r), d2ld = function(r), tr1 = function(r), interp = function(a, b), lo, hi,
# method, ev, rs). dld and d2ld are the first and second derivatives of ld: dld(r) = -tr(G), d2ld(r) = -tr(G^2),
# G = W (I - r W)^-1; tr1(r) = tr(G). interp(a, b) returns a function that gives tr(G) at many values of r in [a, b]
# (for the simulated effects).
# Up to eigen_max units: the eigenvalues of W, and the interval from 1 / (smallest real eigenvalue) to 1 / (largest).
# Above: the exact log-determinant by a sparse LU decomposition at every evaluation (Pace and Barry, 1997), and the
# interval (-1/tau, 1/tau), tau the spectral radius of W or an upper bound for it (1 for row-standardised weights).
# Both intervals are moved inside by 1e-4 of each end. Weights with more than 10% of all pairs linked are refused above
# eigen_max units, because every evaluation would need a dense decomposition.
sp_logdet_engine <- function(W, rowstd, eigen_max = 1500) {
    n <- nrow(W)
    eps <- 1e-4
    if (n <= eigen_max) {
        ev <- eigen(as.matrix(W), only.values = TRUE)$values
        real <- Re(ev[abs(Im(ev)) < 1e-8])
        lo <- if (any(real < 0)) 1 / min(real) else -1
        hi <- if (any(real > 0)) 1 / max(real) else 1
        tr1 <- function(r) sum(Re(ev / (1 - r * ev)))
        list(ld = function(r) sum(log(Mod(1 - r * ev))),
             dld = function(r) -tr1(r),
             d2ld = function(r) sum(Re(-ev^2 / (1 - r * ev)^2)),
             tr1 = tr1, interp = function(a, b) { f <- sp_cheb_pieces(tr1, a, b, lo, hi); function(rv) f(rv)[, 1] },
             lo = lo + eps * abs(lo), hi = hi - eps * abs(hi), method = "eigenvalues", ev = ev, rs = rowstd)
    } else {
        W <- methods::as(W, "CsparseMatrix")
        if (length(W@x) > 0.1 * n * n)
            stop(jmvcore::format(xl("The weights are dense ({pct}% of all pairs of units are neighbours, for example inverse distance without a cutoff). With more than 1500 units the spatial regression needs sparse weights: set a distance cutoff, or use nearest neighbours or a distance band."),
                                 pct = sprintf("%.0f", 100 * length(W@x) / (n * n))), call. = FALSE)
        tau <- sp_spectral_bound(W)
        le <- sp_logdet_sparse(W, -1 / tau, 1 / tau)
        le$lo <- le$lo + eps * abs(le$lo); le$hi <- le$hi - eps * abs(le$hi)
        c(le, list(method = "sparse LU decomposition at every evaluation", ev = NULL, rs = rowstd))
    }
}

# Chebyshev interpolation on [-1, 1]: nodes, coefficients of the interpolant through values at the nodes, coefficients
# of its derivative, and evaluation (Clenshaw).
sp_cheb_nodes <- function(N = 15L) cos(pi * (seq_len(N) - 0.5) / N)
sp_cheb_coef <- function(f) {
    N <- length(f); j <- seq_len(N) - 0.5
    a <- vapply(0:(N - 1), function(k) 2 / N * sum(f * cos(pi * k * j / N)), 0)
    a[1] <- a[1] / 2
    a
}
sp_cheb_der <- function(a) {
    N <- length(a)
    if (N < 2) return(0)
    cc <- numeric(N + 1)
    for (k in (N - 1):1) cc[k] <- cc[k + 2] + 2 * k * a[k + 1]
    b <- cc[seq_len(N - 1)]; b[1] <- b[1] / 2
    b
}
sp_cheb_eval <- function(a, t) {
    N <- length(a); b1 <- b2 <- 0 * t
    if (N >= 2) for (k in (N - 1):1) { b0 <- a[k + 1] + 2 * t * b1 - b2; b2 <- b1; b1 <- b0 }
    a[1] + t * b1 - b2
}

# Piecewise Chebyshev interpolant of a smooth function f(r) (one or more values) on [a, b] inside (lo, hi), where both
# ends may be singularities: 15 exact values per piece, half-width min(0.5 R, d / 3) with R the half-width of (lo, hi)
# and d the distance of the piece's centre to the nearer end. Returns function(rv) -> matrix, one row per value of rv.
sp_cheb_pieces <- function(f, a, b, lo, hi, N = 15L) {
    R <- (hi - lo) / 2
    a <- max(a, lo + 1e-12 * R); b <- min(b, hi - 1e-12 * R)
    hfun <- function(c) min(0.5 * R, min(c - lo, hi - c) / 3)
    pieces <- list(); x <- a
    repeat {
        c <- stats::uniroot(function(c) c - hfun(c) - x, c(x, min(x + 0.55 * R, (x + hi) / 2)), tol = 1e-14 * R)$root
        h <- hfun(c)
        v <- vapply(c + h * sp_cheb_nodes(N), function(r) as.numeric(f(r)), numeric(length(f(c))))
        v <- matrix(v, ncol = N)
        pieces[[length(pieces) + 1]] <- list(c = c, h = h, a = lapply(seq_len(nrow(v)), function(j) sp_cheb_coef(v[j, ])))
        x <- c + h
        if (x >= b || length(pieces) > 400) break
    }
    left <- vapply(pieces, function(p) p$c - p$h, 0)
    function(rv) {
        k <- pmax(1L, findInterval(rv, left)); out <- matrix(NA_real_, length(rv), length(pieces[[1]]$a))
        for (j in unique(k)) {
            i <- which(k == j); p <- pieces[[j]]
            for (q in seq_along(p$a)) out[i, q] <- sp_cheb_eval(p$a[[q]], (rv[i] - p$c) / p$h)
        }
        out
    }
}

# Upper bound on the spectral radius of a sparse W (Collatz-Wielandt: tau(W) <= tau(|W|) <= max_i (|W| x)_i / x_i for
# every positive x). The largest row sum of |W| when the row sums are equal (row-standardised, k nearest neighbours);
# otherwise tightened with x from shifted inverse iteration.
sp_spectral_bound <- function(W, maxit = 30L) {
    A <- W; A@x <- abs(A@x); n <- nrow(A)
    rs <- as.numeric(Matrix::rowSums(A))
    ub <- max(rs)
    if (ub <= 0) stop(xl("The weights have no links at all; check the settings."), call. = FALSE)
    pos <- rs[rs > 0]
    if (max(pos) - min(pos) <= 1e-12 * ub) return(ub)
    mv <- function(x) as.numeric(A %*% x)
    x <- rep(1, n)
    for (it in seq_len(20)) { x <- mv(x) + x; x <- x / max(x); ub <- min(ub, max(mv(x) / x)) }
    I <- Matrix::Diagonal(n)
    for (it in seq_len(maxit)) {
        s <- ub * (1 + 1e-10)
        x2 <- tryCatch(as.numeric(Matrix::solve(s * I - A, x)), error = function(e) NULL)
        if (is.null(x2) || any(!is.finite(x2)) || any(x2 <= 0)) break
        x <- pmax(x2 / max(x2), .Machine$double.xmin)
        new <- max(mv(x) / x)
        done <- ub - new <= 1e-13 * ub
        ub <- min(ub, new)
        if (done) break
    }
    ub
}

# Exact log-determinant of I - r W by a sparse LU decomposition, and its derivatives from a Chebyshev interpolant of 15
# exact log-determinants on a short interval around r (half-width min(0.1 R, d / 4), R the half-width of (lo, hi), d the
# distance to the nearer end that is a singularity). An end is a singularity only when it is the reciprocal of an
# eigenvalue; each end is tested once (near a singularity log|I - rW| changes by more than 1 between 1e-6 R and 1e-3 R
# from it). Next to a regular end the interval keeps its width and is shifted inside.
sp_logdet_sparse <- function(W, lo, hi) {
    n <- nrow(W); R <- (hi - lo) / 2
    I <- Matrix::Diagonal(n)
    # I - rW has the same pattern for every r: its fill-reducing column ordering is computed once (at r = 0.5 hi) and
    # reused, which makes each factorisation about a third faster and leaves |det| unchanged
    q <- Matrix::lu(I - 0.5 * hi * W)@q + 1L
    Iq <- methods::as(I, "CsparseMatrix")[, q, drop = FALSE]; Wq <- W[, q, drop = FALSE]
    cache <- new.env(hash = TRUE)
    ld <- function(r) {
        if (!(r > lo && r < hi)) return(-Inf)
        key <- sprintf("%.17g", r)
        v <- cache[[key]]
        if (is.null(v)) {
            v <- tryCatch({ f <- Matrix::lu(Iq - r * Wq, order = FALSE); sum(log(abs(Matrix::diag(f@U)))) }, error = function(e) -Inf)
            assign(key, v, envir = cache)
        }
        v
    }
    mg <- 1e-12 * R
    sing <- function(e, dir) { a <- ld(e - dir * 1e-6 * R); b <- ld(e - dir * 1e-3 * R); !(is.finite(a) && is.finite(b) && abs(a - b) <= 1) }
    lo_sing <- sing(lo, -1); hi_sing <- sing(hi, 1)
    dist <- function(c) min(if (lo_sing) c - lo else Inf, if (hi_sing) hi - c else Inf)
    place <- function(c, h) {
        if (c - h < lo + mg) c <- lo + mg + h
        if (c + h > hi - mg) c <- hi - mg - h
        c(c, h)
    }
    traces <- function(r, N = 15L) {
        ch <- place(r, min(0.1 * R, dist(r) / 4)); c <- ch[1]; h <- ch[2]
        f <- vapply(c + h * sp_cheb_nodes(N), ld, 0)
        a1 <- sp_cheb_der(sp_cheb_coef(f)); a2 <- sp_cheb_der(a1); t0 <- (r - c) / h
        c(tr1 = -sp_cheb_eval(a1, t0) / h, tr2 = -sp_cheb_eval(a2, t0) / h^2)
    }
    # tr(G) at many values of r in [a, b]: piecewise Chebyshev interpolants of the exact log-determinant (15 nodes per
    # piece, half-width min(0.5 R, d / 3), d the distance of the piece's centre to the nearer singular end).
    interp <- function(a, b, N = 15L) {
        a <- max(a, lo + 1e-12 * R); b <- min(b, hi - 1e-12 * R)
        hfun <- function(c) min(0.5 * R, dist(c) / 3)
        pieces <- list(); x <- a
        repeat {
            c <- stats::uniroot(function(c) c - hfun(c) - x, c(x, if (hi_sing) min(x + 0.55 * R, (x + hi) / 2) else x + 0.55 * R), tol = 1e-14 * R)$root
            ch <- place(c, hfun(c)); c <- ch[1]; h <- ch[2]
            f <- vapply(c + h * sp_cheb_nodes(N), ld, 0)
            pieces[[length(pieces) + 1]] <- list(c = c, h = h, a1 = sp_cheb_der(sp_cheb_coef(f)))
            x <- c + h
            if (x >= b || length(pieces) > 400) break
        }
        left <- vapply(pieces, function(p) p$c - p$h, 0)
        function(rv) {
            k <- pmax(1L, findInterval(rv, left)); out <- numeric(length(rv))
            for (j in unique(k)) { i <- which(k == j); p <- pieces[[j]]; out[i] <- -sp_cheb_eval(p$a1, (rv[i] - p$c) / p$h) / p$h }
            out
        }
    }
    list(ld = ld, dld = function(r) -traces(r)[["tr1"]], d2ld = function(r) -traces(r)[["tr2"]],
         tr1 = function(r) traces(r)[["tr1"]], interp = interp, lo = lo, hi = hi)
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
sp_sreg_optim <- function(y, X, W, model, le, Wy, known = list(), nstart = 4L) {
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
        # SAC: starting values are the lag-only maximum (rho, 0), the error-only maximum (0, lambda), zero, their
        # midpoint and the best two points of a 7 x 7 grid over the square; the four best distinct starts are refined by
        # Newton steps (sp_newton2), and the best result is kept.
        # `known` (the test of remaining dependence): the lag-only or error-only maximum of the fitted model; the start
        # on the other axis is then the best of the grid values with the known parameter at 0 (no new log-determinant)
        f2 <- function(v) { s <- tryCatch(conc(v[1], v[2])$ll, error = function(e) NA); if (is.finite(s)) s else -1e300 }
        gv <- lo + (hi - lo) * c(0.02, 0.15, 0.35, 0.5, 0.65, 0.85, 0.98)
        axis <- function(i) { v <- vapply(gv, function(g) f2(if (i == 1) c(g, 0) else c(0, g)), 0); gv[which.max(v)] }
        if (length(known)) {
            st1 <- if (!is.null(known$rho)) known$rho else axis(1)
            st2 <- if (!is.null(known$lambda)) known$lambda else axis(2)
        } else {
            st1 <- stats::optimize(function(r) f2(c(r, 0)), c(lo, hi), maximum = TRUE)$maximum
            st2 <- stats::optimize(function(l) f2(c(0, l)), c(lo, hi), maximum = TRUE)$maximum
        }
        G <- expand.grid(r = gv, l = gv); G$v <- mapply(function(r, l) f2(c(r, l)), G$r, G$l)
        G <- G[order(-G$v), ][1:2, ]
        cand <- list(c(st1, 0), c(0, st2), c(0, 0), c(st1, st2) / 2, c(G$r[1], G$l[1]), c(G$r[2], G$l[2]))
        cand <- lapply(cand, function(st) pmin(pmax(st, lo), hi))
        cand <- cand[order(-vapply(cand, f2, 0))]
        keep <- list()
        for (st in cand) if (length(keep) < nstart && all(vapply(keep, function(k) max(abs(k - st)) > 1e-3 * (hi - lo), TRUE))) keep[[length(keep) + 1]] <- st
        best <- NULL
        for (st in keep) {
            p <- sp_newton2(f2, st, lo, hi)
            v <- f2(p)
            if (v > -1e300 && (is.null(best) || v > best$value)) best <- list(par = p, value = v)
        }
        if (is.null(best)) stop(xl("The spatial lag + error model did not converge."), call. = FALSE)
        rho <- best$par[1]; lam <- best$par[2]
    }
    list(rho = rho, lambda = lam, conc = conc, WX = WX, useRho = useRho, useLam = useLam)
}

# Newton steps that maximise f(rho, lambda) over the square [lo, hi]^2, in logit coordinates u = logit((p - lo)/(hi - lo))
# (no bound to stop at, so one parameter can approach an end of the interval without the other being left behind);
# gradient and Hessian by central differences; an ascent step when the Hessian is not negative definite; backtracking
# until f does not decrease.
sp_newton2 <- function(f, p, lo, hi) {
    w <- hi - lo
    to_p <- function(u) lo + w * stats::plogis(u)
    g_u <- function(u) f(to_p(u))
    u <- stats::qlogis(pmin(pmax((p - lo) / w, 1e-12), 1 - 1e-12)); fu <- g_u(u)
    h <- 1e-4
    for (it in seq_len(300)) {
        fpp <- g_u(u + c(h, h)); fpm <- g_u(u + c(h, -h)); fmp <- g_u(u + c(-h, h)); fmm <- g_u(u - c(h, h))
        f10 <- g_u(u + c(h, 0)); fm0 <- g_u(u - c(h, 0)); f01 <- g_u(u + c(0, h)); f0m <- g_u(u - c(0, h))
        g <- c((f10 - fm0) / (2 * h), (f01 - f0m) / (2 * h))
        H <- matrix(c((f10 - 2 * fu + fm0) / h^2, (fpp - fpm - fmp + fmm) / (4 * h^2), 0, (f01 - 2 * fu + f0m) / h^2), 2)
        H[1, 2] <- H[2, 1]
        if (any(!is.finite(c(g, H)))) break
        ev <- eigen(H, symmetric = TRUE, only.values = TRUE)$values
        newton <- all(ev < 0)
        step <- if (newton) -solve(H, g) else g / max(abs(ev), 1)
        if (newton && sum(g * step) / 2 < 1e-12 * max(1, abs(fu))) break          # Newton decrement: at the maximum
        if (max(abs(step)) > 5) step <- step * 5 / max(abs(step))
        t <- 1; improved <- FALSE
        while (t > 1e-12) {
            un <- u + t * step; fn <- g_u(un)
            if (is.finite(fn) && fn > fu) { improved <- TRUE; break }
            t <- t / 2
        }
        if (!improved) break
        moved <- max(abs(to_p(un) - to_p(u))); u <- un; fu <- fn
        if (moved < 1e-12 * w) break
    }
    to_p(u)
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
    pnames <- colnames(X); X0 <- X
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
    # SAC: a final Newton step on the analytic score of the concentrated log-likelihood (score of rho
    # -tr(G_A) + e'BWy/s2, of lambda -tr(G_B) + e'Wr/s2; the inverse Hessian is the (rho, lambda) block of V). Taken only
    # for an interior estimate, a step below 1% of a standard error, and no loss of likelihood.
    if (model == "sac" && cv$ok && !isTRUE(out$hit_bound)) {
        r0 <- y - rho * Wy - as.numeric(X %*% beta); Wr0 <- as.numeric(W %*% r0); e0 <- r0 - lam * Wr0
        BWy <- Wy - lam * as.numeric(W %*% Wy)
        sc <- c(-le$tr1(rho) + sum(e0 * BWy) / s2, -le$tr1(lam) + sum(e0 * Wr0) / s2)
        Vs <- cv$V[c("rho", "lambda"), c("rho", "lambda")]; d <- as.numeric(Vs %*% sc)
        new <- c(rho, lam) + d
        if (all(abs(d) < 0.01 * sqrt(diag(Vs))) && all(new > lo & new < hi)) {
            cn <- op$conc(new[1], new[2])
            if (is.finite(cn$ll) && cn$ll >= cc$ll) {
                rho <- new[1]; lam <- new[2]; cc <- cn; beta <- cc$beta; s2 <- cc$s2
                out$rho <- rho; out$lambda <- lam; out$ll <- cc$ll; out$s2 <- s2; out$beta <- beta
                cv <- sp_sreg_vcov(y, X, W, Wy, op$WX, le, pnames, rho, lam, beta, s2, useRho, useLam)
            }
        }
    }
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
    # likelihood ratio tests: against OLS on the covariates without spatial lags (df = the spatial parameters plus the
    # lagged columns), and for SDM and SDEM also against SLX, OLS on the covariates and their lags (df = 1)
    nlag <- ncol(X) - ncol(X0)
    ll_ols0 <- if (nlag > 0) { e0 <- stats::lm.fit(X0, y)$residuals; -n / 2 * (log(2 * pi * (sum(e0^2) / n)) + 1) } else ll_ols
    out$lr <- 2 * (out$ll - ll_ols0); out$lr_df <- cv$nr + nlag
    out$lr_p <- stats::pchisq(out$lr, out$lr_df, lower.tail = FALSE)
    if (nlag > 0) { out$lr_slx <- 2 * (out$ll - ll_ols); out$lr_slx_df <- cv$nr; out$lr_slx_p <- stats::pchisq(out$lr_slx, cv$nr, lower.tail = FALSE) }
    out
}

# Remaining spatial dependence after a SAR or SEM fit: likelihood ratio test against SAC with the same covariates and
# weights (1 df): lambda = 0 after SAR, rho = 0 after SEM. hit_bound: the SAC estimate is at an end of the interval,
# where the maximum may lie beyond it and the statistic may be too small.
sp_remaining <- function(fit, y, X, W) {
    le <- fit$ldeng
    op <- sp_sreg_optim(y, X, W, "sac", le, as.numeric(W %*% y), known = if (fit$model == "sar") list(rho = fit$rho) else list(lambda = fit$lambda), nstart = 3L)
    ll_sac <- op$conc(op$rho, op$lambda)$ll
    lr <- max(0, 2 * (ll_sac - fit$ll))
    at <- function(v) v - le$lo < 1e-3 * abs(le$lo) + 1e-6 || le$hi - v < 1e-3 * abs(le$hi) + 1e-6
    list(lr = lr, df = 1, p = stats::pchisq(lr, 1, lower.tail = FALSE), ll_sac = ll_sac, rho = op$rho, lambda = op$lambda,
         hit_bound = at(op$rho) || at(op$lambda))
}

# ----------------------------------------------------------- impact measures ---

# Average direct / indirect / total effects for the covariates (rows of `vars`: name, beta index, theta index or NA).
# `par` holds rho, beta (all columns of X). `tr` is tr(G) at rho when it is known already (the simulations).
sp_effects_point <- function(rho, beta, vars, W, ldeng, tr = NULL) {
    n <- nrow(W)
    I <- Matrix::Diagonal(n)
    A <- I - rho * W
    one <- rep(1, n)
    # The closed form mean(S 1) = mean(S W 1) = 1 / (1 - rho) holds only when every row of W sums to 1: with
    # row-standardised weights and units without neighbours (rows of zeros) the general form is needed.
    rs1 <- all(abs(Matrix::rowSums(W) - 1) < 1e-12)
    if (rs1) { a <- b <- one } else {
        a <- as.numeric(Matrix::solve(A, one))
        b <- as.numeric(Matrix::solve(A, as.numeric(W %*% one)))
    }
    # tr(S) = n + rho tr(G) and tr(SW) = tr(G), S = (I - rho W)^-1
    if (is.null(tr)) tr <- ldeng$tr1(rho)
    d0 <- (n + rho * tr) / n
    d1 <- tr / n
    m0 <- mean(a); m1 <- mean(b)
    if (rs1) { m0 <- 1 / (1 - rho); m1 <- m0 }
    res <- lapply(seq_len(nrow(vars)), function(v) {
        bk <- beta[vars$b[v]]; th <- if (is.na(vars$t[v])) 0 else beta[vars$t[v]]
        dir <- bk * d0 + th * d1; tot <- bk * m0 + th * m1
        c(direct = dir, indirect = tot - dir, total = tot)
    })
    do.call(rbind, res)
}

# Means of (I - r W)^-1 1 and (I - r W)^-1 W 1 and their derivatives in r (d/dr (I - rW)^-1 v = (I - rW)^-1 W (I - rW)^-1 v).
sp_effects_mult <- function(r, W, deriv = TRUE) {
    n <- nrow(W)
    dense <- length(methods::as(W, "CsparseMatrix")@x) > 0.1 * n * n
    A <- if (dense) diag(n) - r * as.matrix(W) else Matrix::Diagonal(n) - r * W
    f <- if (dense) NULL else Matrix::lu(A)
    sv <- function(v) as.matrix(if (dense) solve(A, v) else Matrix::solve(f, v))
    ab <- sv(cbind(1, as.numeric(Matrix::rowSums(W))))
    out <- c(m0 = mean(ab[, 1]), m1 = mean(ab[, 2]))
    if (deriv) { dd <- sv(as.matrix(W %*% ab)); out <- c(out, dm0 = mean(dd[, 1]), dm1 = mean(dd[, 2])) }
    out
}

# Average direct, indirect and total effects of a model with a spatial lag (SAR, SDM, SAC), with inference
# (LeSage and Pace, 2009, Ch. 2.7, 5.6). With S = (I - rho W)^-1 and G = W S:
#   direct_k = [b_k tr(S) + th_k tr(SW)] / n = [b_k (n + rho tr(G)) + th_k tr(G)] / n,
#   total_k  = b_k mean(S 1) + th_k mean(S W 1),   indirect = total - direct.
# Standard errors by the delta method with the covariance of (rho, b) (d tr(G)/d rho = tr(G^2)). Limits and p-values from
# `nsim` draws of (rho, b) from N(estimate, V), drawn with the Cholesky factor of the correlation matrix scaled by the
# standard errors (so the draws do not depend on the units of the variables), draws of rho outside the admissible
# interval discarded: the limits are percentiles of the simulated effects at the confidence level, and
# p = 2 (min(#effects <= 0, #effects >= 0) + 1) / (B + 1), at most 1. With nsim = 0, or fewer than 2 usable draws, the
# limits and p-values come from the normal distribution with the delta-method standard error.
sp_effects <- function(fit, vars, W, nsim = 50000, seed = 1, level = 0.95) {
    le <- fit$ldeng; n <- nrow(W); rho <- fit$rho; beta <- fit$beta
    tr1 <- le$tr1(rho); tr2 <- -le$d2ld(rho)
    rs1 <- all(abs(Matrix::rowSums(W) - 1) < 1e-12)          # every row sums to 1: mean(S 1) = mean(S W 1) = 1 / (1 - rho)
    mm <- if (rs1) c(m0 = 1 / (1 - rho), m1 = 1 / (1 - rho), dm0 = 1 / (1 - rho)^2, dm1 = 1 / (1 - rho)^2) else sp_effects_mult(rho, W)
    nv <- nrow(vars); hasT <- !is.na(vars$t)
    bk <- beta[vars$b]; th <- ifelse(hasT, beta[ifelse(hasT, vars$t, 1)], 0)
    d0 <- (n + rho * tr1) / n; d1 <- tr1 / n
    dir <- bk * d0 + th * d1; tot <- bk * mm[["m0"]] + th * mm[["m1"]]
    est <- cbind(direct = dir, indirect = tot - dir, total = tot)
    out <- list(est = est, se = NULL, lo = NULL, hi = NULL, p = NULL, nsim = 0, discarded = 0, method = "none")
    if (!isTRUE(fit$vcov_ok)) return(out)
    nm <- c("rho", fit$pnames); V <- fit$vcov[nm, nm, drop = FALSE]; k <- length(nm)
    # delta method: Jacobian of (direct, total) for each covariate with respect to (rho, b)
    Jd <- matrix(0, nv, k); Jt <- matrix(0, nv, k)
    Jd[, 1] <- bk * (tr1 + rho * tr2) / n + th * tr2 / n
    Jt[, 1] <- bk * mm[["dm0"]] + th * mm[["dm1"]]
    for (v in seq_len(nv)) {
        Jd[v, 1 + vars$b[v]] <- d0; Jt[v, 1 + vars$b[v]] <- mm[["m0"]]
        if (hasT[v]) { Jd[v, 1 + vars$t[v]] <- d1; Jt[v, 1 + vars$t[v]] <- mm[["m1"]] }
    }
    vse <- function(J) sqrt(pmax(0, rowSums((J %*% V) * J)))
    out$se <- cbind(vse(Jd), vse(Jt - Jd), vse(Jt))
    a <- (1 - level) / 2
    if (nsim > 0) {
        s <- sqrt(diag(V)); Rc <- tryCatch(chol(V / outer(s, s)), error = function(e) NULL)
        if (!is.null(Rc)) {
            set.seed(seed)
            Z <- matrix(stats::rnorm(nsim * k), nsim, k)
            D <- sweep(Z %*% (Rc * rep(s, each = k)), 2, c(rho, beta), "+")      # Rc diag(s) is the Cholesky factor of V
            keep <- D[, 1] > le$lo & D[, 1] < le$hi
            out$discarded <- sum(!keep); D <- D[keep, , drop = FALSE]
            B <- nrow(D)
            if (B >= 2) {
                rv <- D[, 1]
                trv <- le$interp(min(rv), max(rv))(rv)
                mv <- if (rs1) cbind(1 / (1 - rv), 1 / (1 - rv)) else sp_cheb_pieces(function(r) sp_effects_mult(r, W, FALSE), min(rv), max(rv), le$lo, le$hi)(rv)
                lo <- hi <- pv <- matrix(NA_real_, nv, 3)
                for (v in seq_len(nv)) {
                    bs <- D[, 1 + vars$b[v]]; ts <- if (hasT[v]) D[, 1 + vars$t[v]] else 0
                    ds <- bs * (n + rv * trv) / n + ts * trv / n
                    to <- bs * mv[, 1] + ts * mv[, 2]
                    sims <- cbind(ds, to - ds, to)
                    for (j in 1:3) {
                        q <- stats::quantile(sims[, j], c(a, 1 - a), names = FALSE)
                        lo[v, j] <- q[1]; hi[v, j] <- q[2]
                        pv[v, j] <- min(1, 2 * (min(sum(sims[, j] <= 0), sum(sims[, j] >= 0)) + 1) / (B + 1))
                    }
                }
                out$lo <- lo; out$hi <- hi; out$p <- pv; out$nsim <- B; out$method <- "draws"
                return(out)
            }
        }
    }
    z <- stats::qnorm(1 - a)
    out$lo <- est - z * out$se; out$hi <- est + z * out$se; out$p <- 2 * stats::pnorm(-abs(est / out$se)); out$method <- "delta"
    out
}
