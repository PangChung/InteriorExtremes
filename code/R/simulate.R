## Exact simulation of the sBR model (code/R/model.R) from (Gam, xi).
## Under P_k (the law of W/W(s_k) tilted by W(s_k)),
##   log{W_j/W_k} = (xi_j - xi_k) T + E_j - g_jk - log Phi(xi_j) + log Phi(xi_k),
## with T ~ N(0,1) restricted to T > -xi_k, E_j = Gt_j - Gt_k for a centred Gaussian vector Gt with semivariogram gamma
## (independent of T), and g the scale semivariogram.

make.sampler <- function(Gam, xi){
    D = ncol(Gam); o = 2:D; K1 = outer(Gam[o,1], Gam[o,1], "+") - Gam[o,o]
    L = t(chol(K1)); lf = pnorm(xi, log.p = TRUE); G = scale.vario(Gam, xi)
    draw = function(k){                                          # one draw of W/W_k under P_k (component k equals 1)
        tt = -qnorm(log(runif(1)) + lf[k], log.p = TRUE)            # T > -xi_k, by inversion on the log scale
        gt = c(0, L %*% rnorm(D - 1))
        exp((xi - xi[k])*tt + gt - gt[k] - G[,k] - lf + lf[k]) }
    list(D = D, draw = draw)
}
## n exact max-stable samples (unit Frechet margins): extremal functions algorithm of Dombry, Engelke & Oesting (2016)
simu.maxstable <- function(n, S){
    D = S$D
    one = function(i){ r = rexp(1); z = S$draw(1)/r
        for(j in 2:D){ r = rexp(1)
            while(1/r > z[j]){ zt = S$draw(j)/r
                if(!any(zt[1:(j-1)] > z[1:(j-1)])) z = pmax(z, zt); r = r + rexp(1) } }
        z }
    matrix(unlist(lapply(seq_len(n), one)), byrow = TRUE, ncol = D)
}
## n angles from the normalised spectral measure for the L1 norm: a uniform site j, V ~ P_j, angle V / sum(V)
simu.angles <- function(n, S) t(vapply(seq_len(n), function(i){ v = S$draw(sample.int(S$D, 1)); v/sum(v) }, numeric(S$D)))
## n exact r_p-Pareto samples (r_p the normalised power mean; r_1 = mean). p = 1: X = R D w with R unit Pareto.
## p > 1: rejection from r_1-Pareto candidates (Theorem r_pareto_simulation): accept X/M when r_p(X) > M = D^{1-1/p}.
simu.rpareto <- function(n, S, p = 1, batch = 2000){
    D = S$D; draw1 = function(m) (1/runif(m))*D*simu.angles(m, S)
    if(p == 1) return(list(X = draw1(n), acc = 1))
    M = if(is.infinite(p)) D else D^(1 - 1/p); out = NULL; tried = 0
    while(NROW(out) < n){ X = draw1(batch); tried = tried + batch; keep = r.p(X, p) > M; out = rbind(out, X[keep,,drop=FALSE]/M) }
    list(X = out[seq_len(n),,drop=FALSE], acc = sum(NROW(out))/tried)
}
