## Red Sea: annual maxima of the 299 cells between 22.2 and 27.4 N (along-sea coordinate between 250 and 850 km) on the unit Frechet scale,
## data/redsea_sub_gev.rds. Margins: GEV for the annual maxima m_st of the standardised daily anomalies, with location mu_s + beta_s c_st, scale
## sigma_s and a common shape; c_st is the mean anomaly of year t within 200 km of cell s, leaving out the 61 days centred at the day of the
## maximum. Needs data/raw/redsea_sst.rds (not in the repository).
##   Rscript code/application/prep_redsea.R ["out='<file>'"]
source("code/R/utils.R"); source("code/R/redsea_anomalies.R"); A = parse.args(list(out = "data/redsea_sub_gev.rds"))
gev.margins = function(sub){ R2 = redsea.anomalies(); n = nrow(R2)/365; yr = rep(seq_len(n), each = 365)
    stopifnot(ncol(R2) == ncol(d$Z), n == nrow(d$Z)); am = apply(R2[, sub], 2, function(x) tapply(x, yr, max))
    stopifnot(all(sapply(seq_along(sub), function(j) cor(am[,j], d$Z[, sub[j]], method = "spearman")) > 0.999))   # same sites, same years
    day = apply(R2[, sub], 2, function(x) tapply(seq_along(x), yr, function(i) i[which.max(x[i])])); cs = rbind(0, apply(R2, 2, cumsum))
    Dk = as.matrix(dist(d$loc.km)); C = sapply(seq_along(sub), function(j){ nb = which(Dk[sub[j],] <= 200); sapply(seq_len(n), function(t){
        a = (t - 1)*365 + 1; b = t*365; w0 = max(a, day[t, j] - 30); w1 = min(b, day[t, j] + 30)
        mean((cs[b + 1, nb] - cs[a, nb] - cs[w1 + 1, nb] + cs[w0, nb])/(365 - (w1 - w0 + 1))) }) })
    nll = function(p, y, c, xi){ s = exp(p[3]); t = 1 + xi*(y - p[1] - p[2]*c)/s; if(any(t <= 0)) return(1e10)
        v = sum(log(s) + (1 + 1/xi)*log(t) + t^(-1/xi)); if(is.finite(v)) v else 1e10 }
    fit1 = function(y, c, xi){ s0 = sd(y)*sqrt(6)/pi; b = coef(lm(y ~ c)); b[1] = b[1] - 0.5772*s0
        ex = if(xi < 0) max(y - b[1] - b[2]*c) else max(b[1] + b[2]*c - y); if(ex > 0) s0 = max(s0, 1.5*abs(xi)*ex)   # start inside the support
        o = optim(c(b, log(s0)), nll, y = y, c = c, xi = xi, control = list(maxit = 5000, reltol = 1e-10))
        optim(o$par, nll, y = y, c = c, xi = xi, control = list(maxit = 5000, reltol = 1e-12)) }
    run = function(xi){ f = lapply(seq_along(sub), function(j) fit1(am[,j], C[,j], xi)); v = sapply(f, `[[`, "value"); stopifnot(all(v < 1e9)); list(f = f, v = sum(v)) }
    g = seq(-0.475, 0.075, 0.05); pv = sapply(g, function(x) run(x)$v); k = min(max(which.min(pv), 2), length(g) - 1)
    xi = g[k] + 0.025*(pv[k - 1] - pv[k + 1])/(pv[k - 1] - 2*pv[k] + pv[k + 1]); f = run(xi)$f
    par = t(sapply(f, function(o) c(mu = o$par[1], beta = o$par[2], sigma = exp(o$par[3]))))
    Z = sapply(seq_along(sub), function(j) (1 + xi*(am[,j] - par[j, 1] - par[j, 2]*C[,j])/par[j, 3])^(1/xi))
    list(Z = Z, gev = list(par = par, xi = xi, covariate = C, maxima = am)) }

d = readRDS("data/redsea.rds"); P = prcomp(d$loc.km)$x[,1]; P = P*sign(cor(P, d$lonlat[,2])); sub = which(P > 250 & P <= 850); m = gev.margins(sub)
saveRDS(list(Z = m$Z, u = 5, loc.km = d$loc.km[sub,], loc.unit = 100, lonlat = d$lonlat[sub,], sites = sub, gev = m$gev), A$out, compress = "xz")
logf("%d cells, shape %.3f, %d years with mean > 5", length(sub), m$gev$xi, sum(rowMeans(m$Z) > 5))
