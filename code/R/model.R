## Skewed Brown-Resnick (sBR) model:
##   Y(s) = xi(s)|U| + G(s),  G zero-mean Gaussian with covariance Sigma and semivariogram gamma,  U ~ N(0,1) independent of G,
##   W(s) = exp{Y(s) - a(s)},  a(s) = log 2 + {Sigma(s,s) + xi(s)^2}/2 + log Phi(xi(s)).
## The model depends on (gamma, xi) only. The skew-normal scale matrix Sigma + xi xi' has semivariogram
## gamma_ij + (xi_i - xi_j)^2/2, called the scale semivariogram below.
## Loading: xi(s) = xibar + sum_j b_j K_j(s), with basis functions K_j; xi = 0 is the Brown-Resnick (BR) model.
## Functions take the semivariogram matrix Gam = [gamma(s_i - s_j)] and the loading vector xi.

## ---------- semivariograms, basis, loading ----------
vario.iso <- function(D0, lambda, vartheta) (D0/lambda)^vartheta                      # D0: distance matrix
aniso.mat <- function(zeta, m) matrix(c(cos(zeta), m*sin(zeta), -sin(zeta), m*cos(zeta)), 2, 2)
vario.aniso <- function(loc, lambda, vartheta, zeta, m) (as.matrix(dist(loc %*% t(aniso.mat(zeta, m))))/lambda)^vartheta
scale.vario <- function(Gam, xi) Gam + outer(xi, xi, "-")^2/2
## Brown-Resnick approximation of the sBR model M = list(Gam, xi), of second order in xi, with semivariogram
## gamma_ij + (1/2 - 1/pi)(xi_i - xi_j)^2; used for starting values
br.surrogate <- function(M) list(Gam = M$Gam + (0.5 - 1/pi)*outer(M$xi, M$xi, "-")^2, xi = 0*M$xi)

## ---------- spectral log-intensity (conditioning on one site) ----------
## Log intensity (exponent-measure density) at the rows of X (all sites observed), conditioning on site 1:
## with o = 2..D, z = log(x_o/x_1) + G_o1 + log Phi(xi_o) - log Phi(xi_1), Gamma_1 = [G_i1 + G_j1 - G_ij]_{i,j in o},
## v = R^{-T}(xi_o - xi_1), k = 1 - v'v, alpha = R^{-1} v / sqrt(k) (R = chol(Gamma_1)),
##   log lambda(x) = log phi_{Gamma_1}(z) + log Phi(z'alpha + xi_1/sqrt(k)) - log Phi(xi_1) - sum log x - log x_1.
## G is the scale semivariogram matrix (scale.vario).
ll.all <- function(G, xi, X){
    m = nrow(X); D = ncol(X); o = 2:D; gi = G[o,1]
    R = tryCatch(chol(outer(gi, gi, "+") - G[o,o]), error = function(e) NULL); if(is.null(R)) return(rep(-Inf, m))
    lf = pnorm(xi, log.p = TRUE); Zc = log(X[,o,drop=FALSE]) - log(X[,1]) + rep(gi + lf[o] - lf[1], each = m)
    W = backsolve(R, t(Zc), transpose = TRUE)
    v = backsolve(R, xi[o] - xi[1], transpose = TRUE); k = 1 - sum(v^2); if(!is.finite(k) || k <= 0) return(rep(-Inf, m))
    al = backsolve(R, v)/sqrt(k)
    -0.5*colSums(W^2) - sum(log(diag(R))) - (D-1)/2*log(2*pi) + pnorm(c(Zc %*% al) + xi[1]/sqrt(k), log.p = TRUE) -
        lf[1] - rowSums(log(X)) - log(X[,1])
}
## the same for events observed at the sites U only (Florida: dry hours are missing), conditioning on U[1]
ll.U <- function(U, Xg, G, xi, lf){
    m = nrow(Xg); if(length(U) == 1) return(-2*log(Xg[,1]))
    i = U[1]; o = U[-1]; gi = G[o,i]
    R = tryCatch(chol(outer(gi, gi, "+") - G[o,o,drop=FALSE]), error = function(e) NULL); if(is.null(R)) return(rep(-Inf, m))
    Zc = log(Xg[,-1,drop=FALSE]) - log(Xg[,1]) + rep(gi + lf[o] - lf[i], each = m); W = backsolve(R, t(Zc), transpose = TRUE)
    v = backsolve(R, xi[o] - xi[i], transpose = TRUE); k = 1 - sum(v^2); if(!is.finite(k) || k <= 0) return(rep(-Inf, m))
    al = backsolve(R, v)/sqrt(k)
    -0.5*colSums(W^2) - sum(log(diag(R))) - length(o)/2*log(2*pi) + pnorm(c(Zc %*% al) + xi[i]/sqrt(k), log.p = TRUE) -
        lf[i] - rowSums(log(Xg)) - log(Xg[,1])
}
## log intensity of each event as a function of (G, xi); W: logical matrix of observed sites (NULL = complete).
## Events with the same observed sites share one factorisation; nc: number of parallel workers.
make.ll <- function(X, W = NULL, nc = 1){
    if(is.null(W)) return(function(G, xi) ll.all(G, xi, X))
    key = apply(W, 1, function(w) paste(which(w), collapse = ",")); grp = unname(split(seq_len(nrow(X)), key))
    grp = grp[order(-sapply(grp, function(g) sum(W[g[1],])))]; Us = lapply(grp, function(g) which(W[g[1],]))
    Xs = lapply(seq_along(grp), function(k) X[grp[[k]], Us[[k]], drop = FALSE])
    run = function(ks, G, xi, lf) lapply(ks, function(k) ll.U(Us[[k]], Xs[[k]], G, xi, lf))
    chunks = split(seq_along(grp), rep(seq_len(nc), length.out = length(grp))); ord = if(nc == 1) seq_along(grp) else unlist(chunks)
    function(G, xi){ lf = pnorm(xi, log.p = TRUE)
        v = if(nc == 1) run(seq_along(grp), G, xi, lf) else { r = mc.check(parallel::mclapply(chunks, run, G = G, xi = xi, lf = lf, mc.cores = nc))
            unlist(r, recursive = FALSE) }
        out = numeric(nrow(X)); for(j in seq_along(ord)) out[grp[[ord[j]]]] = v[[j]]; out }
}

## ---------- bivariate quantities ----------
## Bivariate normal cdf P(X < h, Y < k), corr r, vectorised: Genz's BVND algorithm (TVPACK), with 6, 12 or 20 Gauss-Legendre
## points for |r| < 0.3, < 0.75 and otherwise, as in Genz's code
.gl = list(list(x = c(-0.9324695142031522, -0.6612093864662647, -0.2386191860831970), w = c(0.1713244923791705, 0.3607615730481384, 0.4679139345726904)),
           list(x = c(-0.9815606342467191, -0.9041172563704750, -0.7699026741943050, -0.5873179542866171, -0.3678314989981802, -0.1252334085114692),
                w = c(0.04717533638651177, 0.1069393259953183, 0.1600783285433464, 0.2031674267230659, 0.2334925365383547, 0.2491470458134029)),
           list(x = c(-0.9931285991850949, -0.9639719272779138, -0.9122344282513259, -0.8391169718222188, -0.7463319064601508,
                      -0.6360536807265150, -0.5108670019508271, -0.3737060887154196, -0.2277858511416451, -0.07652652113349733),
                w = c(0.01761400713915212, 0.04060142980038694, 0.06267204833410906, 0.08327674157670475, 0.1019301198172404,
                      0.1181945319615184, 0.1316886384491766, 0.1420961093183821, 0.1491729864726037, 0.1527533871307259)))
pbvn <- function(h, k, r){
    n = max(length(h), length(k), length(r)); h = rep_len(-h, n); k = rep_len(-k, n); r = rep_len(r, n)   # upper-tail form
    out = numeric(n); ng = ifelse(abs(r) < 0.3, 1L, ifelse(abs(r) < 0.75, 2L, 3L))
    for(g in 1:3){ lo = abs(r) < 0.925 & ng == g; if(!any(lo)) next
        hh = h[lo]; kk = k[lo]; hk = hh*kk; hs = (hh^2 + kk^2)/2; asr = asin(r[lo]); s = 0; X = .gl[[g]]$x; Wt = .gl[[g]]$w
        for(i in seq_along(X)) for(sg in c(1, -1)){ sn = sin(asr*(sg*X[i] + 1)/2); s = s + Wt[i]*exp((sn*hk - hs)/(1 - sn^2)) }
        out[lo] = s*asr/(4*pi) + pnorm(-hh)*pnorm(-kk) }
    hi = abs(r) >= 0.925
    if(any(hi)){ hh = h[hi]; kk = k[hi]; rr = r[hi]; kk[rr < 0] = -kk[rr < 0]; hk = hh*kk; bv = numeric(length(hh))
        inner = abs(rr) < 1
        if(any(inner)){ H = hh[inner]; K = kk[inner]; HK = hk[inner]; as = (1 - rr[inner])*(1 + rr[inner]); a = sqrt(as)
            bs = (H - K)^2; cc = (4 - HK)/8; dd = (12 - HK)/16
            b0 = a*exp(-(bs/as + HK)/2)*(1 - cc*(bs - as)*(1 - dd*bs/5)/3 + cc*dd*as^2/5)
            b = sqrt(bs); t2 = ifelse(HK > -160, exp(-HK/2)*sqrt(2*pi)*pnorm(-b/a)*b*(1 - cc*bs*(1 - dd*bs/5)/3), 0); b0 = b0 - t2
            a2 = a/2; X = .gl[[3]]$x; Wt = .gl[[3]]$w
            for(i in seq_along(X)) for(sg in c(1, -1)){ xs = (a2*(sg*X[i] + 1))^2; rs = sqrt(1 - xs); ar = -(bs/xs + HK)/2
                add = a2*Wt[i]*exp(ar)*(exp(-HK*(1 - rs)/(2*(1 + rs)))/rs - (1 + cc*xs*(1 + dd*xs))); b0 = b0 + ifelse(ar > -100, add, 0) }
            bv[inner] = -b0/(2*pi) }
        pos = rr > 0; bv[pos] = bv[pos] + pnorm(-pmax(hh[pos], kk[pos]))
        neg = !pos; if(any(neg)){ bv[neg] = -bv[neg]; H = hh[neg]; K = kk[neg]; add = ifelse(K > H, ifelse(H < 0, pnorm(K) - pnorm(H), pnorm(-H) - pnorm(-K)), 0)
            bv[neg] = bv[neg] + add }
        out[hi] = bv }
    pmin(pmax(out, 0), 1)
}
## F_k(b) = P_k(log(W_j/W_k) <= b - g - log Phi(xi_j) + log Phi(xi_k)) for a pair (k, j): with the scale semivariogram
## g = gam + (xi_j - xi_k)^2/2 and sigma = sqrt(2g), F_k = Phi_2(b/sigma, xi_k; (xi_k - xi_j)/sigma) / Phi(xi_k), on the log scale
logF.pair <- function(b, gam, xk, xj){ s = sqrt(2*gam + (xj - xk)^2); log(pbvn(b/s, xk, (xk - xj)/s)) - pnorm(xk, log.p = TRUE) }
## bivariate max-stable log density at (x1, x2):
##   V = F_1/x1 + F_2/x2, -dV/dx_k = F_k/x_k^2, d2V/dx1dx2 = -lambda(x1, x2), f = exp(-V) (V_1 V_2 - V_12).
## gam, xi1, xi2 are per pair; ip maps each observation to its pair (default: one observation per pair).
ldens.pair <- function(x1, x2, gam, xi1, xi2, ip = seq_along(gam)){
    g = gam + (xi1 - xi2)^2/2; lf1 = pnorm(xi1, log.p = TRUE); lf2 = pnorm(xi2, log.p = TRUE); s2 = 2*g; s = sqrt(s2)
    c12 = g + lf2 - lf1; r1 = (xi1 - xi2)/s; v = -r1; k = 1 - v^2; al = v/(s*sqrt(k)); be = xi1/sqrt(k)        # per pair
    lx = log(x2/x1); b1 = lx + c12[ip]; b2 = -lx + (g + lf1 - lf2)[ip]
    F1 = pbvn(b1/s[ip], xi1[ip], r1[ip])/exp(lf1[ip]); F2 = pbvn(b2/s[ip], xi2[ip], -r1[ip])/exp(lf2[ip])
    ll = -0.5*b1^2/s2[ip] - (0.5*log(s2) + 0.5*log(2*pi) + lf1)[ip] + pnorm(b1*al[ip] + be[ip], log.p = TRUE) - 2*log(x1) - log(x2)  # intensity
    -(F1/x1 + F2/x2) + log(F1*F2/(x1*x2)^2 + exp(ll))
}
## bivariate extremal coefficient, stable on the log scale for any level: theta_ij = sum_k E[Phi((b_k + delta U)/sqrt(2 gam)) | U < xi_k]
cond.term <- function(gam, xk, xo){ lk = pnorm(xk, log.p = TRUE); lo = pnorm(xo, log.p = TRUE); dd = xk - xo; g = gam + dd^2/2; s = sqrt(2*gam)
    integrate(function(p) pnorm((lo - lk + g - dd*qnorm(log(p) + lk, log.p = TRUE))/s), 0, 1, rel.tol = 1e-8, subdivisions = 500L)$value }
theta.pair <- function(gam, xi1, xi2) if(gam <= 0) 1 else cond.term(gam, xi1, xi2) + cond.term(gam, xi2, xi1)
theta.pairs <- function(Gam, xi, pairs) apply(pairs, 1, function(p) theta.pair(Gam[p[1],p[2]], xi[p[1]], xi[p[2]]))

## ---------- risk functionals (normalised: r_0 = r_1 = mean, r_p = power mean, r_Inf = max) ----------
r.p <- function(X, p){ X = as.matrix(X); if(is.infinite(p)) return(apply(X, 1, max)); if(p == 1) return(rowMeans(X))
    m = apply(X, 1, max); m*rowMeans((X/m)^p)^(1/p) }

## ---------- blocks of sites (block spectral likelihood, code/R/objectives.R) ----------
## overlap = FALSE: square tiles of side w (units of loc); overlap = TRUE: one window of side w centred at every site
## (duplicates removed). Blocks with fewer than min.size sites are dropped.
tile.blocks <- function(loc, w, min.size = 3, overlap = FALSE){
    B = if(overlap) unique(lapply(seq_len(nrow(loc)), function(i) which(abs(loc[,1] - loc[i,1]) <= w/2 + 1e-9 & abs(loc[,2] - loc[i,2]) <= w/2 + 1e-9))) else {
        key = paste(floor((loc[,1] - min(loc[,1]))/w + 1e-9), floor((loc[,2] - min(loc[,2]))/w + 1e-9)); unname(split(seq_len(nrow(loc)), key)) }
    B[lengths(B) >= min.size] }
## median distance between two sites of the same block, the starting value of the range in block fits
block.lag <- function(loc, blocks) median(unlist(lapply(blocks, function(B) c(dist(loc[B,,drop=FALSE])))))

## ---------- local loading basis (basis = 'local' of code/application/run_app.R; not used in the paper) ----------
## Wendland bumps (1 - t)^4 (4t + 1), t = d/(r.fac s), on a square grid of knots of spacing s; linear terms projected out,
## orthonormal, unit sd over the sites
local.basis <- function(loc, s, r.fac = 1.5){ P = prcomp(loc)$x
    g = as.matrix(expand.grid(seq(min(P[,1]) - s/2, max(P[,1]) + s/2, by = s), seq(min(P[,2]) - s/2, max(P[,2]) + s/2, by = s)))
    dk = sqrt(outer(P[,1], g[,1], "-")^2 + outer(P[,2], g[,2], "-")^2); dk = dk[, apply(dk, 2, min) <= s/2, drop = FALSE]
    t = pmin(dk/(r.fac*s), 1); Phi = (1 - t)^4*(4*t + 1); xy = cbind(1, scale(loc, scale = FALSE))
    q = qr(Phi - xy %*% solve(crossprod(xy), crossprod(xy, Phi)), tol = 1e-7)
    structure(qr.Q(q)[, seq_len(q$rank), drop = FALSE]*sqrt(nrow(loc)), n.knots = ncol(dk)) }

## ---------- graph-Laplacian loading basis (basis = 'lap' of code/application/run_app.R; Red Sea) ----------
## The m smoothest eigenvectors of the graph Laplacian of the sites (Gaussian weights with bandwidth sig, neighbours within nb),
## which follow the shape of the region. They are computed on the core of the region (sites with at least core.min others within
## 45 km) and extended to the remaining sites by averaging over neighbours; linear terms projected out, orthonormal, unit sd.
lap.basis <- function(loc, m, nb = 30, sig = 20, core.min = 7){ E = as.matrix(dist(loc)); core = rowSums(E <= 45) - 1 >= core.min
    reach = which(core)[which.max(rowSums(E[core, core] <= 45))]                                    # largest connected piece of the core
    repeat{ nx = which(core & colSums(E[reach,,drop = FALSE] <= nb) > 0); if(length(nx) == length(reach)) break; reach = nx }
    core[-reach] = FALSE; Ec = E[core, core]; W = ifelse(Ec <= nb & Ec > 0, exp(-Ec^2/(2*sig^2)), 0); ev = eigen(diag(rowSums(W)) - W, symmetric = TRUE)
    nc = ncol(W); if(ev$values[nc - 1] < 1e-8) stop("lap.basis: the core of the region is not connected")
    X = matrix(NA, nrow(loc), m + 2); X[core,] = ev$vectors[, nc - seq_len(m + 2)]                     # skip the constant mode
    while(anyNA(X[,1])){ todo = which(is.na(X[,1])); A = (E[todo, !is.na(X[,1]), drop = FALSE] <= nb)*1; ok = rowSums(A) > 0
        if(!any(ok)) stop("lap.basis: sites out of reach of the core"); X[todo[ok],] = (A[ok,,drop = FALSE] %*% X[!is.na(X[,1]),,drop = FALSE])/rowSums(A[ok,,drop = FALSE]) }
    xy = cbind(1, scale(loc, scale = FALSE)); q = qr(X - xy %*% solve(crossprod(xy), crossprod(xy, X)), tol = 1e-7)
    structure(qr.Q(q)[, seq_len(min(m, q$rank)), drop = FALSE]*sqrt(nrow(loc)), core = core) }
