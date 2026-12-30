## Max-stability test of Koh, Koch and Davison (2025) for the Red Sea data (299 cells, 31 years).
## Statistic: Anderson-Darling distance between the yearly values max_s log z_sm and a Gumbel(mu_S, 1) distribution.
## Null distribution: parametric bootstrap. Each replicate simulates 31 max-stable vectors from the empirical angular measure of the
## daily anomalies (radius above its p-quantile, empirical-likelihood weights), puts them on the fitted GEV margins, refits the
## margins and recomputes the statistic. Writes results/tables_redsea_checks/koh_test_B<B>_p<p>.rds.
## The daily temperatures (data/raw/redsea_sst.rds) are not in the repository.
##   Rscript code/application/koh_test.R B=500 ncores=8 p=0.9
source("code/R/utils.R"); A = parse.args(list(B = 200, ncores = 8, p = 0.9, seed = 1, S = "all"))
suppressMessages(library(matrixStats))
d = readRDS("data/redsea_sub_gev.rds"); g = d$gev; M = nrow(d$Z); D = ncol(d$Z); C = g$covariate
## ---- statistic ----
AD = function(z){ x = sort(apply(log(z), 1, max)); mu = -log(mean(exp(-x))); F = exp(-exp(-(x - mu))); n = length(x)
    c(A2 = -n - mean((2*seq_len(n) - 1)*(log(F) + log(1 - rev(F)))), mu = mu) }
## ---- GEV covariate margins with a common shape (as gev.margins in code/application/prep_redsea_sub.R) ----
nll = function(p, y, c, xi){ s = exp(p[3]); t = 1 + xi*(y - p[1] - p[2]*c)/s; if(any(t <= 0)) return(1e10)
    v = sum(log(s) + (1 + 1/xi)*log(t) + t^(-1/xi)); if(is.finite(v)) v else 1e10 }
fit1 = function(y, c, xi){ s0 = sd(y)*sqrt(6)/pi; b = coef(lm(y ~ c)); b[1] = b[1] - 0.5772*s0
    ex = if(xi < 0) max(y - b[1] - b[2]*c) else max(b[1] + b[2]*c - y); if(ex > 0) s0 = max(s0, 1.5*abs(xi)*ex)
    o = optim(c(b, log(s0)), nll, y = y, c = c, xi = xi, control = list(maxit = 5000, reltol = 1e-10))
    optim(o$par, nll, y = y, c = c, xi = xi, control = list(maxit = 5000, reltol = 1e-12)) }
margins = function(am){ run = function(xi){ f = lapply(seq_len(D), function(j) fit1(am[,j], C[,j], xi)); list(f = f, v = sum(sapply(f, `[[`, "value"))) }
    gr = seq(-0.475, 0.075, 0.05); pv = sapply(gr, function(x) run(x)$v); k = min(max(which.min(pv), 2), length(gr) - 1)
    xi = gr[k] + 0.025*(pv[k - 1] - pv[k + 1])/(pv[k - 1] - 2*pv[k] + pv[k + 1]); f = run(xi)$f
    par = t(sapply(f, function(o) c(o$par[1:2], exp(o$par[3]))))
    z = sapply(seq_len(D), function(j) (1 + xi*(am[,j] - par[j,1] - par[j,2]*C[,j])/par[j,3])^(1/xi)); list(z = z, xi = xi) }
## ---- empirical angular measure of the daily anomalies, EL weights ----
source("code/R/redsea_anomalies.R"); Y = redsea.anomalies()[, d$sites]; stopifnot(nrow(Y) == 365*M)
Yf = apply(Y, 2, function(y) -1/log(rank(y)/(length(y) + 1))); R = rowSums(Yf); keep = R > quantile(R, A$p); W = Yf[keep,]/R[keep]; n0 = nrow(W)
G = sweep(W, 2, 1/D)[, -D]                                                                          # constraint: sum_i q_i W_i = 1/D (rows of W sum to 1)
llog = function(x, e){ i = x < e; r = x; r[!i] = log(x[!i]); r[i] = log(e) - 1.5 + 2*x[i]/e - (x[i]/e)^2/2; r }   # Owen's pseudo-logarithm
el.weights = function(G){ n = nrow(G); e = 1/n; lam = rep(0, ncol(G))
    for(it in 1:200){ x = 1 + drop(G %*% lam); i = x < e; d1 = ifelse(i, 2/e - 2*x/e^2, 1/x); d2 = ifelse(i, -1/e^2, -1/x^2)
        gr = colSums(G*d1); H = crossprod(G*sqrt(-d2)); step = solve(H + 1e-10*diag(ncol(G)), gr)
        f0 = sum(llog(x, e)); t = 1; repeat{ l1 = lam + t*step; if(sum(llog(1 + drop(G %*% l1), e)) >= f0 || t < 1e-8) break; t = t/2 }
        lam = l1; if(max(abs(gr)) < 1e-9) break }
    x = 1 + drop(G %*% lam); q = 1/(n*x); list(q = q/sum(q), ok = all(x > e), it = it, err = max(abs(colSums(q*G)/sum(q)))) }
el = el.weights(G); q = el$q
cat(sprintf("daily obs %d, p = %.2f: n0 = %d angles in D = %d; EL weights: inside hull %s, %d Newton steps, max |sum q (W - 1/D)| %.1e, n0 * max q %.1f, ESS %.0f\n",
            nrow(Y), A$p, n0, D, el$ok, el$it, el$err, n0*max(q), 1/sum(q^2)))
## ---- Algorithm 1: max-stable vector with unit Frechet margins from the angular measure (W, q) ----
rms = function(){ Z = numeric(D); Rs = 0; repeat{ E = cumsum(rexp(4000)); Rk = 1/(Rs + E/D)                         # Rs: running 1/R*
        Z = pmax(Z, colMaxs(Rk*W[sample.int(n0, 4000, TRUE, q),, drop = FALSE])); Rs = 1/Rk[4000]; if(Rk[4000] < min(Z)) return(Z) } }
## ---- observed statistic and bootstrap ----
obs = AD(d$Z); cat(sprintf("observed: A2 = %.3f, mu_S = %.3f (log V(1,...,1); theta_S = %.1f of %d)\n", obs[1], obs[2], exp(obs[2]), D))
P = g$par; t0 = proc.time()[3]
one = function(b){ set.seed(A$seed*1e5 + b); Zs = t(replicate(M, rms()))
    am = sapply(seq_len(D), function(j) P[j,1] + P[j,2]*C[,j] + P[j,3]*(Zs[,j]^g$xi - 1)/g$xi)
    mz = margins(am); c(AD(mz$z), xi = mz$xi, AD(Zs)) }                                           # last two: known margins (no refit)
T = do.call(rbind, parallel::mclapply(seq_len(A$B), one, mc.cores = A$ncores, mc.set.seed = FALSE))
colnames(T) = c("A2", "mu", "xi", "A2.known", "mu.known")
pv = (1 + sum(T[, "A2"] >= obs[1]))/(A$B + 1)
cat(sprintf("B = %d (%.0f s): p-value %.3f; bootstrap A2 quantiles 50/90/95/99%%: %s; xi-hat mean %.3f (fitted %.3f); mu_S boot mean %.3f\n",
            A$B, proc.time()[3] - t0, pv, paste(sprintf("%.3f", quantile(T[, "A2"], c(.5, .9, .95, .99))), collapse = "/"), mean(T[, "xi"]), g$xi, mean(T[, "mu"])))
saveRDS(list(obs = obs, boot = T, p.value = pv, args = A, n0 = n0, el = el[c("ok", "it", "err")]),
        file.path("results/tables_redsea_checks", sprintf("koh_test_B%d_p%g.rds", A$B, A$p)))
