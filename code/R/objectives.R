## Objective functions (to be minimised) for the spectral likelihood, the pairwise likelihood and gradient score matching.
## Each takes a function par2model(par) returning list(Gam = semivariogram matrix, xi = loading) or NULL (invalid).

## spectral likelihood: minus the mean log intensity of the selected, threshold-scaled events; ll = make.ll(X, W, nc).
## Returns Inf outside [lb, ub] or if a term is not finite.
obj.spectral <- function(ll, par2model, lb, ub) function(par){
    if(any(par < lb | par > ub)) return(Inf); M = par2model(par); if(is.null(M)) return(Inf)
    v = ll(scale.vario(M$Gam, M$xi), M$xi); if(all(is.finite(v))) -mean(v) else Inf }

## pairwise likelihood of max-stable data Z (n x D, unit Frechet) over the pairs in `pairs` (npair x 2)
obj.pairwise <- function(Z, pairs, par2model, lb, ub){
    x1 = c(Z[, pairs[,1]]); x2 = c(Z[, pairs[,2]]); n = nrow(Z); ip = rep(seq_len(nrow(pairs)), each = n)
    function(par){ if(any(par < lb | par > ub)) return(Inf); M = par2model(par); if(is.null(M)) return(Inf)
        v = ldens.pair(x1, x2, M$Gam[pairs], M$xi[pairs[,1]], M$xi[pairs[,2]], ip)
        if(all(is.finite(v))) -mean(v) else Inf }
}

## gradient score matching (de Fondeville & Davison 2018) for r_p-Pareto events X (scaled so that r_p(x) >= 1, all sites
## observed), with the weights w_i(x) = x_i {1 - exp(1 - r_p(x))} of code/legacy/pareto_inference.R. The objective is
##   mean over events of sum_i [ 2 w_i dw_i/dx_i d_i + w_i^2 (d2_i + d_i^2/2) ],  d_i = dlog lambda/dx_i, d2_i = d2log lambda/dx_i^2,
## with the derivatives of the conditioning-site log intensity of ll.all (site 1) computed analytically.
sm.score <- function(X, Gam, xi, p){
    n = nrow(X); D = ncol(X); o = 2:D; G = scale.vario(Gam, xi); gi = G[o,1]
    R = tryCatch(chol(outer(gi, gi, "+") - G[o,o]), error = function(e) NULL); if(is.null(R)) return(Inf)
    A = chol2inv(R); lf = pnorm(xi, log.p = TRUE)
    v = backsolve(R, xi[o] - xi[1], transpose = TRUE); k = 1 - sum(v^2); if(!is.finite(k) || k <= 0) return(Inf)
    al = c(backsolve(R, v))/sqrt(k); be = xi[1]/sqrt(k)
    U = log(X); Z = U[,o,drop=FALSE] - U[,1] + rep(gi + lf[o] - lf[1], each = n)
    s = c(Z %*% al) + be; z1 = exp(dnorm(s, log = TRUE) - pnorm(s, log.p = TRUE)); z1p = -z1*(s + z1)
    Gz = -Z %*% A + outer(z1, al)                                            # d g / d z
    Gu = cbind(-rowSums(Gz), Gz)                                             # d g / d log x
    Hu = cbind(-sum(A) + z1p*sum(al)^2, matrix(-diag(A), n, D-1, byrow = TRUE) + outer(z1p, al^2))
    Lu = Gu - 1; Lu[,1] = Lu[,1] - 1                                         # d log lambda / d log x
    d1 = Lu/X; d2 = (Hu - Lu)/X^2
    r = r.p(X, p); e = exp(1 - r)
    dr = if(is.infinite(p)) (X == apply(X, 1, max))*1 else if(p == 1) matrix(1/D, n, D) else (X/r)^(p-1)/D
    w = X*(1 - e); dw = (1 - e) + X*e*dr
    val = rowSums(2*w*dw*d1 + w^2*(d2 + d1^2/2)); if(all(is.finite(val))) mean(val) else Inf
}
obj.score <- function(X, p, par2model, lb, ub) function(par){
    if(any(par < lb | par > ub)) return(Inf); M = par2model(par); if(is.null(M)) return(Inf); sm.score(X, M$Gam, M$xi, p) }

## block spectral likelihood: for each block B of sites, the rows (days, years) with r_B(z) = mean_B(z) > u, scaled by u, and the
## sBR intensity of z_B. Use obj.spectral(make.ll.block(bd), ...).
## block.data: the exceedances of each block, the row of each block exceedance (for clustering) and their number n.
block.data <- function(Z, blocks, u){ sel = lapply(blocks, function(B) which(rowMeans(Z[, B, drop = FALSE]) > u)); k = lengths(sel) > 0
    list(Xs = Map(function(B, s) Z[s, B, drop = FALSE]/u, blocks[k], sel[k]), Bs = blocks[k], row = unlist(sel[k]), n = sum(lengths(sel)), u = u) }
make.ll.block <- function(bd) function(G, xi) unlist(lapply(seq_along(bd$Bs), function(k){ B = bd$Bs[[k]]; ll.all(G[B, B, drop = FALSE], xi[B], bd$Xs[[k]]) }))
## pairwise likelihood by row: ll(G, xi) with G = scale.vario(Gam, xi), as for make.ll, returning for each row of the max-stable
## data Z (n x D, unit Frechet; years) the sum of the bivariate log densities over `pairs` (npair x 2)
make.ll.pair <- function(Z, pairs){ x1 = c(Z[, pairs[,1]]); x2 = c(Z[, pairs[,2]]); n = nrow(Z); ip = rep(seq_len(nrow(pairs)), each = n); row = rep(seq_len(n), nrow(pairs))
    function(G, xi){ a = xi[pairs[,1]]; b = xi[pairs[,2]]; c(rowsum(ldens.pair(x1, x2, G[pairs] - (a - b)^2/2, a, b, ip), row)) } }

## joint sandwich (Godambe) covariance of composite-likelihood estimators fitted to the same clustered data.
## cl.scores(f, q, cl): cluster scores and Hessian of sum f at the estimate q; f(q) returns one log-likelihood value per term and
## cl gives the cluster (row of Z) of each term. godambe.cov(G): joint covariance of the fits in the list G, with blocks
## H_a^-1 J_ab H_b^-1; NULL if a derivative is not finite or a Hessian is not negative definite.
cl.scores <- function(f, q, cl){ S = numDeriv::jacobian(f, q, method = "simple"); H = numDeriv::hessian(function(t) sum(f(t)), q, method.args = list(r = 2, d = 0.01))
    list(s = rowsum(S, cl), H = H) }
godambe.cov <- function(G){ if(any(sapply(G, function(g) !all(is.finite(g$s)) || !all(is.finite(g$H)) || max(eigen(g$H, symmetric = TRUE, only.values = TRUE)$values) >= 0))) return(NULL)
    cls = sort(unique(unlist(lapply(G, function(g) as.numeric(rownames(g$s))))))
    P = do.call(cbind, lapply(G, function(g){ M = matrix(0, length(cls), ncol(g$s)); M[match(as.numeric(rownames(g$s)), cls),] = g$s; M %*% solve(g$H) }))
    crossprod(P) }
