## Data of the Red Sea application: the 299 cells between 22.2 and 27.4 N (along-sea coordinate between 250 and 850 km).
## margins = 'gev' (the paper): GEV fitted to the annual maxima m_st of the standardised daily anomalies, with location mu_s + beta_s c_st,
##   scale sigma_s and a common shape. The covariate c_st is the mean anomaly of year t within 200 km of cell s, leaving out the 61 days
##   centred at the day of the maximum. Writes data/redsea_sub_gev.rds, with maxima on the unit Frechet scale.
## margins = 'rank': empirical ranks. Writes data/redsea_sub.rds.
## Spectral likelihood events: the years with regional mean above u = 5.
## The daily temperatures (data/raw/redsea_sst.rds) are not in the repository.
##   Rscript code/application/prep_redsea_sub.R "margins='gev'"
source("code/R/utils.R"); source("code/R/redsea_anomalies.R"); A = parse.args(list(margins = "gev", u = 5, out = ""))
logf = function(...) cat(sprintf(...), "\n")
suppressMessages(library(mgcv)); k.vals = c(3, 5, 8, 12); k.vals.nl = c(5, 7, 10, 14)
## tprs.basis, nl.basis, check.basis: as in code/application/prep_data.R
tprs.basis = function(loc, k){ df = data.frame(x = loc[,1], y = loc[,2]); xy = cbind(df$x - mean(df$x), df$y - mean(df$y))
    X = if(k == 3) xy else smoothCon(s(x, y, bs = "tp", k = k), data = df, knots = NULL, absorb.cons = TRUE)[[1]]$X
    q = qr(cbind(xy, X), tol = 1e-7); B = qr.Q(q)[, seq_len(q$rank), drop = FALSE]*sqrt(nrow(loc)); stopifnot(q$rank == k - 1)
    sg = sign(colSums(B*cbind(xy, X)[, q$pivot[seq_len(q$rank)]])); sg[sg == 0] = 1; B %*% diag(sg, ncol(B)) }
nl.basis = function(loc, k){ B = tprs.basis(loc, k)[, -(1:2), drop = FALSE]; xy = cbind(1, loc)                # drop x, y
    stopifnot(max(abs(crossprod(xy, B))) < 1e-8*nrow(loc)*max(abs(xy))); B }
check.basis = function(B) stopifnot(max(abs(colMeans(B))) < 1e-10, max(abs(crossprod(B)/nrow(B) - diag(ncol(B)))) < 1e-10)
## GEV margins with a background covariate in the location (margins = 'gev')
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

d = readRDS("data/redsea.rds"); P = prcomp(d$loc.km)$x; P1 = P[,1]*sign(cor(P[,1], d$lonlat[,2])); P2 = P[,2]
sub = which(P1 > 250 & P1 <= 850); L = d$loc.km[sub,]; D = length(sub); u = A$u
mg = if(A$margins == "rank") list(Z = apply(d$Z[, sub], 2, function(z) -1/log(rank(z)/(length(z) + 1))), gev = NULL) else if(A$margins == "gev") gev.margins(sub) else stop("margins: 'rank' or 'gev'")
Z = mg$Z; ev = which(rowMeans(Z) > u)
emp = function(i, j) min(2, max(1, 1/mean(1/pmax(Z[,i], Z[,j]))))
ref.sites = sapply(quantile(P1[sub], c(0.3, 0.7)), function(x){ i = which(abs(P1[sub] - x) < 15); i[which.min(abs(P2[sub][i] - median(P2[sub][i])))] })
names(ref.sites) = c("30%", "70%"); emp.ref = sapply(ref.sites, function(j) sapply(seq_len(D), function(i) if(i == j) 1 else emp(i, j)))
set.seed(1); pairs = t(replicate(2000, sample(D, 2))); emp.pairs = apply(pairs, 1, function(p) emp(p[1], p[2]))
bases = lapply(k.vals, function(k){ B = tprs.basis(L, k); check.basis(B); B }); names(bases) = k.vals
bases.nl = lapply(k.vals.nl, function(k){ B = nl.basis(L, k); check.basis(B); B }); names(bases.nl) = k.vals.nl
out = if(nzchar(A$out)) A$out else if(A$margins == "rank") "data/redsea_sub.rds" else sprintf("data/redsea_sub_%s.rds", A$margins)
saveRDS(list(X = Z[ev,], Z = Z, events = ev, u = u, loc.km = L, bases = bases, bases.nl = bases.nl, lonlat = d$lonlat[sub,], loc.unit = 100,
             ref.sites = ref.sites, emp.ref = emp.ref, pairs = pairs, emp.pairs = emp.pairs, sites = sub, region = c(P1.lo = 250, P1.hi = 850), margins = A$margins, gev = mg$gev,
             note = sprintf("Red Sea subregion 22.2-27.4 N (sites: indices in data/redsea.rds); %s margins; X: the years with regional mean > %g; Z: all years (block spectral likelihood)",
                            if(A$margins == "rank") "rank" else "GEV (background covariate in the location)", u)),
        out, compress = "xz")
logf("Red Sea subregion, %s margins: D = %d (%.1f-%.1f N), %d events (mean > %g) in years %s [mean > 10: %d]; ref sites %s%s; written %s", A$margins, D, min(d$lonlat[sub,2]),
     max(d$lonlat[sub,2]), length(ev), u, paste(ev, collapse = " "), sum(rowMeans(Z) > 10), paste(ref.sites, collapse = ", "),
     if(is.null(mg$gev)) "" else sprintf("; xi %.3f, max z %.0f", mg$gev$xi, max(Z)), out)
