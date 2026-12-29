if (!exists("xl", mode = "function")) xl <- function(text) text   # translator; defined in common.R inside the module
# Geographically weighted regression (Brunsdon, Fotheringham and Charlton, 1996; Fotheringham et al., 2002). Base R only.
# Conventions follow the GWmodel package: adaptive bandwidth = number of nearest neighbours (the unit itself counts as the first),
# AICc = 2 n ln(sqrt(RSS / n)) + n ln(2 pi) + n (n + tr(S)) / (n - 2 - tr(S)),
# standard errors use sigma^2 = RSS / (n - 2 tr(S) + tr(S'S)); the effective number of parameters is 2 tr(S) - tr(S'S).
# Local R2 = 1 - weighted RSS / weighted TSS around the weighted mean (GWmodel's Local_R2 is defined differently).

sp_dist_matrix <- function(xy, lonlat) {
    n <- nrow(xy)
    if (n > 4000) stop(xl("Geographically weighted regression is limited to 4000 units (it needs the full distance matrix)."), call. = FALSE)
    if (!lonlat) return(as.matrix(stats::dist(xy)))
    D <- matrix(0, n, n)
    for (i in seq_len(n)) D[i, ] <- sp_dist_from(xy, i, TRUE)
    D
}

sp_gwr_weights <- function(d, b, kernel) {
    switch(kernel,
           gaussian = exp(-0.5 * (d / b)^2),
           exponential = exp(-d / b),
           bisquare = (1 - (d / b)^2)^2 * (d < b),                    # arithmetic in place of ifelse: the same values, faster
           tricube = (1 - (d / b)^3)^3 * (d < b),
           boxcar = as.numeric(d <= b),
           stop(xl("Unknown kernel."), call. = FALSE))
}

# Bandwidth of unit i: adaptive = distance to the N-th nearest unit (itself first), fixed = bw.
sp_gwr_bw_i <- function(d, bw, adaptive) {
    if (!adaptive) return(bw)
    k <- min(length(d), max(1, round(bw)))
    sort(d, partial = k)[k]
}

# One pass: coefficients, hat diagonal, fitted values. `full` also returns standard-error ingredients, tr(S'S) and local R2.
# The order of each column of D is computed once per fit (`ord`), so a unit's adaptive
# bandwidth is a lookup and the units with positive weight are a prefix of that order (truncated kernels); only
# those units enter the local regression; without `full` a Cholesky solve for the two right-hand sides needed
# (X'Wy and x_i) replaces the solve for all columns of X'W. Same results to rounding.
sp_chol_solve <- function(A, B) {
    R <- tryCatch(chol(A), error = function(e) NULL)
    if (is.null(R)) return(tryCatch(solve(A, B), error = function(e) NULL))
    backsolve(R, forwardsolve(t(R), B))
}

sp_gwr_order <- function(D) apply(D, 2, order)

# Units with positive weight around unit i and their weights (as sp_gwr_bw_i and sp_gwr_weights give them).
sp_gwr_local <- function(D, ord, i, bw, adaptive, kernel) {
    n <- nrow(D); col <- ord[, i]
    b <- if (adaptive) D[col[min(n, max(1, round(bw)))], i] else bw
    if (kernel %in% c("gaussian", "exponential")) {
        w <- sp_gwr_weights(D[, i], b, kernel); pos <- which(w > 0)
        return(list(pos = pos, w = w[pos], wself = w[i]))
    }
    le <- kernel == "boxcar"                                       # boxcar keeps d <= b, the others d < b
    inside <- function(m) { d <- D[col[m], i]; if (le) d <= b else d < b }
    if (adaptive) {
        m <- min(n, max(1, round(bw)))
        while (m >= 1 && !inside(m)) m <- m - 1
        while (m < n && inside(m + 1)) m <- m + 1
    } else {                                                       # binary search in the sorted column
        lo <- 0L; hi <- n
        while (lo < hi) { mid <- (lo + hi + 1L) %/% 2L; if (inside(mid)) lo <- mid else hi <- mid - 1L }
        m <- lo
    }
    pos <- col[seq_len(m)]
    list(pos = pos, w = sp_gwr_weights(D[pos, i], b, kernel), wself = sp_gwr_weights(0, b, kernel))
}

# The weighted cross-products of all units from one matrix product, K (Z_a Z_b), with K[i, j] the weight of unit j
# around unit i and Z = [X, y]; unit i's own weight (1) can be removed (cross-validation). Used for the kernels without
# zero weights (Gaussian, exponential), where every unit enters every local regression, and for every kernel up to
# 1,500 units, where it is faster than the local regressions one by one. Returns the n x (p + 1)^2 matrix of the
# entries of Z'W_i Z and the number of positive weights of each unit, or NULL (then the units are done one by one).
sp_gwr_moments <- function(y, X, D, bw, adaptive, kernel, ord, loo = FALSE) {
    smooth <- kernel %in% c("gaussian", "exponential")
    if (!smooth && nrow(D) > 1500) return(NULL)
    n <- length(y); Z <- cbind(X, y); q <- ncol(Z)
    b <- if (adaptive) D[cbind(ord[min(n, max(1, round(bw))), ], seq_len(n))] else rep(bw, n)
    # row i: the weights around unit i (D symmetric; b recycled over the rows)
    K <- if (kernel == "gaussian") exp((D * D) * (-0.5 / b^2)) else if (kernel == "exponential") exp(D * (-1 / b)) else array(sp_gwr_weights(D / b, 1, kernel), dim(D))
    P <- Z[, rep(seq_len(q), q), drop = FALSE] * Z[, rep(seq_len(q), each = q), drop = FALSE]
    S <- K %*% P
    if (loo) S <- S - P                                         # unit i's own weight is 1: leave it out
    # positive weights: the weights fall with distance, so a unit has more than p - 1 positive weights besides its own
    # when the weight of its (p + 1)-th nearest other unit is positive (exp underflows only far beyond the bandwidth)
    p <- ncol(X); kk <- min(n, p + 2)
    w_k <- K[cbind(seq_len(n), ord[kk, ])]
    npos <- if (smooth && all(w_k > 0)) rep(n, n) - loo else rowSums(K > 0) - loo
    list(S = S, npos = npos, q = q)
}

# Solves the n systems A_i s = r_i at once, A_i symmetric positive definite (p x p), by elimination without pivoting
# vectorised over the units. A: n x p x p array; R: n x p x k array. NULL when a pivot is not positive (then the
# caller solves unit by unit).
sp_gwr_batch_solve <- function(A, R) {
    p <- dim(A)[2]; k <- dim(R)[3]
    for (j in seq_len(p)) {
        piv <- A[, j, j]
        if (any(!is.finite(piv)) || any(piv <= 1e-13 * pmax(1, abs(A[, 1, 1])))) return(NULL)
        if (j < p) for (r in (j + 1):p) {
            f <- A[, r, j] / piv
            A[, r, j:p] <- A[, r, j:p, drop = FALSE] - f * A[, j, j:p, drop = FALSE]
            R[, r, ] <- R[, r, , drop = FALSE] - f * R[, j, , drop = FALSE]
        }
    }
    S <- R
    for (j in p:1) {
        acc <- R[, j, , drop = FALSE]
        if (j < p) for (c in (j + 1):p) acc <- acc - A[, j, c] * S[, c, , drop = FALSE]
        S[, j, ] <- acc / A[, j, j]
    }
    S
}

sp_gwr_pass <- function(y, X, D, bw, adaptive, kernel, full = FALSE, tick = NULL, ord = NULL) {
    n <- length(y); p <- ncol(X)
    if (is.null(ord)) ord <- sp_gwr_order(D)
    if (!full && !is.null(mo <- sp_gwr_moments(y, X, D, bw, adaptive, kernel, ord))) {
        if (any(mo$npos <= p)) return(NULL)
        Sa <- array(mo$S, c(n, mo$q, mo$q)); A <- Sa[, 1:p, 1:p, drop = FALSE]
        sol <- sp_gwr_batch_solve(A, array(c(Sa[, 1:p, p + 1], X), c(n, p, 2)))
        if (!is.null(sol)) {
            beta <- sol[, , 1, drop = TRUE]; if (p == 1) beta <- matrix(beta, n)
            hs <- sol[, , 2, drop = TRUE]; if (p == 1) hs <- matrix(hs, n)
            return(list(beta = beta, sii = rowSums(X * hs), yhat = rowSums(X * beta), cc = NULL, stS = numeric(n), r2 = numeric(n)))
        }
        beta <- matrix(NA_real_, n, p); sii <- numeric(n); yhat <- numeric(n)
        for (i in seq_len(n)) {
            if (!is.null(tick) && i %% 200 == 0) tick()
            if (mo$npos[i] <= p) return(NULL)
            G <- matrix(mo$S[i, ], mo$q); xi <- X[i, ]
            sol <- sp_chol_solve(G[1:p, 1:p, drop = FALSE], cbind(G[1:p, p + 1], xi))
            if (is.null(sol)) return(NULL)
            bi <- as.numeric(sol[, 1]); beta[i, ] <- bi; yhat[i] <- sum(xi * bi); sii[i] <- sum(xi * sol[, 2])     # own weight 1
        }
        return(list(beta = beta, sii = sii, yhat = yhat, cc = NULL, stS = numeric(n), r2 = numeric(n)))
    }
    beta <- matrix(NA_real_, n, p); sii <- numeric(n); yhat <- numeric(n)
    Z <- cbind(X, y)
    cc <- if (full) matrix(NA_real_, n, p) else NULL
    stS <- numeric(n); r2 <- numeric(n)
    for (i in seq_len(n)) {
        if (!is.null(tick) && i %% 20 == 0) tick()
        lw <- sp_gwr_local(D, ord, i, bw, adaptive, kernel)
        pos <- lw$pos; wp <- lw$w
        if (length(pos) <= p) return(NULL)
        xi <- X[i, ]
        if (!full) {
            # X'WX and X'Wy from one cross-product of the rows of [X, y] with positive weight
            Zp <- Z[pos, , drop = FALSE]; G <- crossprod(Zp, Zp * wp)
            sol <- sp_chol_solve(G[1:p, 1:p, drop = FALSE], cbind(G[1:p, p + 1], xi))
            if (is.null(sol)) return(NULL)
            bi <- as.numeric(sol[, 1])
            beta[i, ] <- bi; yhat[i] <- sum(xi * bi); sii[i] <- lw$wself * sum(xi * sol[, 2])
        } else {
            Xp <- X[pos, , drop = FALSE]; yp <- y[pos]
            XtW <- t(Xp * wp); A <- XtW %*% Xp
            C <- tryCatch(solve(A, XtW), error = function(e) NULL)
            if (is.null(C)) return(NULL)
            bi <- as.numeric(C %*% yp)
            beta[i, ] <- bi; yhat[i] <- sum(xi * bi)
            ip <- match(i, pos); sii[i] <- if (is.na(ip)) 0 else sum(xi * C[, ip])
            Si <- as.numeric(xi %*% C)
            stS[i] <- sum(Si^2)
            cc[i, ] <- rowSums(C^2)
            fl <- as.numeric(Xp %*% bi); sw <- sum(wp); ybar <- sum(wp * yp) / sw
            tss <- sum(wp * (yp - ybar)^2); r2[i] <- if (tss > 0) 1 - sum(wp * (yp - fl)^2) / tss else NA_real_
        }
    }
    list(beta = beta, sii = sii, yhat = yhat, cc = cc, stS = stS, r2 = r2)
}

sp_gwr_aicc <- function(y, yhat, trS) {
    n <- length(y); rss <- sum((y - yhat)^2)
    if (n - 2 - trS <= 0) return(Inf)
    2 * n * log(sqrt(rss / n)) + n * log(2 * pi) + n * (n + trS) / (n - 2 - trS)
}

sp_gwr_cv <- function(y, X, D, bw, adaptive, kernel, tick = NULL, ord = NULL) {
    n <- length(y); p <- ncol(X); cv <- 0
    if (is.null(ord)) ord <- sp_gwr_order(D)
    if (!is.null(mo <- sp_gwr_moments(y, X, D, bw, adaptive, kernel, ord, loo = TRUE))) {
        if (any(mo$npos <= p)) return(Inf)
        Sa <- array(mo$S, c(n, mo$q, mo$q))
        sol <- sp_gwr_batch_solve(Sa[, 1:p, 1:p, drop = FALSE], array(Sa[, 1:p, p + 1], c(n, p, 1)))
        if (!is.null(sol)) { b <- matrix(sol[, , 1], n); return(sum((y - rowSums(X * b))^2)) }
        for (i in seq_len(n)) {
            if (!is.null(tick) && i %% 200 == 0) tick()
            if (mo$npos[i] <= p) return(Inf)
            G <- matrix(mo$S[i, ], mo$q)
            bi <- sp_chol_solve(G[1:p, 1:p, drop = FALSE], G[1:p, p + 1])
            if (is.null(bi)) return(Inf)
            cv <- cv + (y[i] - sum(X[i, ] * bi))^2
        }
        return(cv)
    }
    for (i in seq_len(n)) {
        if (!is.null(tick) && i %% 20 == 0) tick()
        lw <- sp_gwr_local(D, ord, i, bw, adaptive, kernel)
        keep <- lw$pos != i & lw$w > 0; pos <- lw$pos[keep]                 # leave unit i out
        if (length(pos) <= p) return(Inf)
        Xp <- X[pos, , drop = FALSE]; XtW <- t(Xp * lw$w[keep])
        bi <- sp_chol_solve(XtW %*% Xp, XtW %*% y[pos])
        if (is.null(bi)) return(Inf)
        cv <- cv + (y[i] - sum(X[i, ] * bi))^2
    }
    cv
}

# Bandwidth selection on the AICc (or the cross-validation score). The criterion can have several local minima, so:
#  1. the golden-section search over the whole range (the search of version 1.0.0, unchanged): for adaptive bandwidths
#     the two whole numbers next to its result are compared;
#  2. the criterion at 10 equally spaced bandwidths over the same range (whole numbers for adaptive), then the same
#     golden-section search between the two neighbours of the best of them (skipped when the result of 1 lies between
#     them); that grid point is kept if it is better;
#  3. the better of 1 and 2 (1 when they tie: when 2 is not lower by more than 1e-9 of the criterion, the size of the
#     search's own numerical error, so a fixed bandwidth does not change in its last digits for nothing);
#  4. for adaptive bandwidths, every whole number within 5 of the result, inside the range; the best is kept.
# Every criterion value is stored, so no bandwidth is computed twice; an adaptive bandwidth is stored under its number
# of neighbours, round(bw) (the only way the fit uses it), so the fractional points of the golden-section search that
# round to the same number are not computed again. Returns the bandwidth, its criterion, the
# number of criterion evaluations, and the result of step 1 alone.
sp_gwr_grid <- 10L
sp_gwr_select <- function(y, X, D, adaptive, kernel, criterion = "aicc", tick = NULL, ord = NULL) {
    n <- length(y); p <- ncol(X)
    if (is.null(ord)) ord <- sp_gwr_order(D)
    cache <- new.env(hash = TRUE); nev <- 0L
    score <- function(bw) {
        key <- if (adaptive) sprintf("%d", as.integer(min(n, max(1, round(bw))))) else sprintf("%.17g", bw); v <- cache[[key]]
        if (!is.null(v)) return(v)
        if (!is.null(tick)) tick()
        nev <<- nev + 1L
        v <- if (criterion == "cv") sp_gwr_cv(y, X, D, bw, adaptive, kernel, tick, ord = ord)
             else { r <- sp_gwr_pass(y, X, D, bw, adaptive, kernel, tick = tick, ord = ord); if (is.null(r)) Inf else sp_gwr_aicc(y, r$yhat, sum(r$sii)) }
        if (!is.finite(v)) v <- 1e300
        assign(key, v, envir = cache)
        v
    }
    if (adaptive) { lo <- max(p + 2, 5); hi <- n } else {
        dmax <- max(D); dmin <- stats::quantile(D[D > 0], 0.01); lo <- as.numeric(dmin); hi <- dmax
    }
    golden <- function(a, z, tol) {
        bw <- stats::optimize(score, c(a, z), tol = tol)$minimum
        if (adaptive) { cand <- unique(pmin(hi, pmax(lo, c(floor(bw), ceiling(bw))))); bw <- cand[which.min(vapply(cand, score, 0))] }
        c(bw = bw, s = score(bw))
    }
    r1 <- golden(lo, hi, if (adaptive) 0.5 else (hi - lo) * 1e-4)                     # 1. the search of version 1.0.0
    grid <- seq(lo, hi, length.out = sp_gwr_grid); if (adaptive) grid <- unique(round(grid))
    gs <- vapply(grid, score, 0); j <- which.min(gs)                                   # 2. the grid, refined around its best point
    a <- grid[max(1, j - 1)]; z <- grid[min(length(grid), j + 1)]
    # the refinement between the grid neighbours is needed only when the search of step 1 ended outside them (another
    # minimum); inside them it would end at the same minimum, so it is skipped
    r2 <- if (r1[["bw"]] >= a && r1[["bw"]] <= z) r1 else golden(a, z, if (adaptive) 0.5 else (z - a) * 1e-4)
    if (gs[j] < r2[["s"]]) r2 <- c(bw = grid[j], s = gs[j])
    r <- if (r2[["s"]] < r1[["s"]] - 1e-9 * abs(r1[["s"]])) r2 else r1                 # 3. the better (1 on a tie)
    if (adaptive) {                                                                    # 4. whole numbers within 5
        cand <- setdiff(seq(max(lo, r[["bw"]] - 5), min(hi, r[["bw"]] + 5)), r[["bw"]])
        cs <- vapply(cand, score, 0)
        if (length(cs) && min(cs) < r[["s"]]) r <- c(bw = cand[which.min(cs)], s = min(cs))
    }
    list(bw = r[["bw"]], score = r[["s"]], evaluations = nev, search_bw = r1[["bw"]], search_score = r1[["s"]])
}

sp_gwr <- function(y, X, xy, lonlat = FALSE, kernel = "bisquare", adaptive = TRUE, bw = NULL, criterion = "aicc", tick = NULL) {
    n <- length(y); p <- ncol(X)
    # The local regressions use the covariates scaled to unit root mean square (column scaling does
    # not change the fit, the hat matrix or the t values), so very large or small units do not make the local
    # systems singular; coefficients and standard errors are scaled back below.
    sc <- sqrt(colMeans(X^2)); sc[!(sc > 0)] <- 1; Xo <- X; X <- X / rep(sc, each = n)
    D <- sp_dist_matrix(xy, lonlat)
    ord <- sp_gwr_order(D)
    if (is.null(bw)) {
        sel <- sp_gwr_select(y, X, D, adaptive, kernel, criterion, tick, ord = ord)
        bw <- sel$bw
    } else sel <- NULL
    r <- sp_gwr_pass(y, X, D, bw, adaptive, kernel, full = TRUE, tick = tick, ord = ord)
    if (is.null(r)) stop(xl("The bandwidth is too small: a local regression has too few observations with positive weight. Increase the bandwidth."), call. = FALSE)
    trS <- sum(r$sii); trStS <- sum(r$stS)
    rss <- sum((y - r$yhat)^2)
    sigma2 <- rss / (n - 2 * trS + trStS)
    se <- sqrt(sigma2 * r$cc)
    tss <- sum((y - mean(y))^2)
    ols <- stats::lm.fit(X, y); rss0 <- sum(ols$residuals^2)
    r$beta <- r$beta / rep(sc, each = n); se <- se / rep(sc, each = n)
    out <- list(beta = r$beta, se = se, tval = r$beta / se, yhat = r$yhat, resid = y - r$yhat, localR2 = r$r2, trS = trS, trStS = trStS, rss = rss,
                enp = 2 * trS - trStS, sigma2 = sigma2, bw = bw, adaptive = adaptive, kernel = kernel, n = n, p = p, hat = r$sii,
                aicc = sp_gwr_aicc(y, r$yhat, trS), aic = 2 * n * log(sqrt(rss / n)) + n * log(2 * pi) + n + trS,
                r2 = 1 - rss / tss, r2adj = 1 - (1 - (1 - rss / tss)) * (n - 1) / (n - trS - 1),
                ols_coef = as.numeric(ols$coefficients) / sc, ols_aicc = sp_gwr_aicc(y, y - ols$residuals, p), ols_r2 = 1 - rss0 / tss,
                ols_se = sqrt(diag(solve(crossprod(X))) * rss0 / (n - p)) / sc, selection = sel, criterion = criterion)
        out
}
