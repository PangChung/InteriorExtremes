## Build the analysis files of the simulations and applications:
##   data/sim_inputs.rds   15 x 15 grid and loading basis
##   data/florida.rds      hourly totals on the unit Pareto scale for the events used in the fits, from data/raw/florida_hourly.RData
##   data/redsea.rds       annual maxima at the 1,043 cells of the Red Sea on the unit Frechet scale
## Loading bases: thin-plate regression splines (Wood, 2003) of rank k over the sites, without the constant, orthogonal and with unit
## sd; bases.nl leaves out the linear terms x and y. Florida margins: empirical distribution function with a generalised Pareto tail
## above the 95% quantile of the positive values; dry hours are missing (0); events r_0 > u_p, the 95% quantile of r_p.
##   Rscript code/application/prep_data.R
logf = function(...) cat(sprintf(...), "\n")
suppressMessages(library(mgcv)); k.vals = c(3, 5, 8, 12); k.vals.nl = c(5, 7, 10, 14)
tprs.basis = function(loc, k){ df = data.frame(x = loc[,1], y = loc[,2]); xy = cbind(df$x - mean(df$x), df$y - mean(df$y))
    X = if(k == 3) xy else smoothCon(s(x, y, bs = "tp", k = k), data = df, knots = NULL, absorb.cons = TRUE)[[1]]$X
    q = qr(cbind(xy, X), tol = 1e-7); B = qr.Q(q)[, seq_len(q$rank), drop = FALSE]*sqrt(nrow(loc)); stopifnot(q$rank == k - 1)
    sg = sign(colSums(B*cbind(xy, X)[, q$pivot[seq_len(q$rank)]])); sg[sg == 0] = 1; B %*% diag(sg, ncol(B)) }
nl.basis = function(loc, k){ B = tprs.basis(loc, k)[, -(1:2), drop = FALSE]; xy = cbind(1, loc)                # drop x, y
    stopifnot(max(abs(crossprod(xy, B))) < 1e-8*nrow(loc)*max(abs(xy))); B }
check.basis = function(B) stopifnot(max(abs(colMeans(B))) < 1e-10, max(abs(crossprod(B)/nrow(B) - diag(ncol(B)))) < 1e-10)

### simulations ###
d = 15; coord = as.matrix(expand.grid(1:d, 1:d)); Ks = tprs.basis(coord, 5); check.basis(Ks); Ks.nl = nl.basis(coord, 7); check.basis(Ks.nl)
saveRDS(list(coord = coord, K = Ks, k = 5, K.nl = Ks.nl, k.nl = 7,
             note = "15 x 15 grid; K: thin-plate basis of rank 5 (x, y and two non-linear functions); K.nl: the four non-linear functions of the basis of rank 7"),
        "data/sim_inputs.rds")
logf("simulations: TPRS basis k = 5 (%d columns), non-linear k = 7 (%d columns); written data/sim_inputs.rds", ncol(Ks), ncol(Ks.nl))

### Florida: needs data/raw/florida_hourly.RData (not in the repository) ###
if(!file.exists("data/raw/florida_hourly.RData")) quit(save = "no")
e = new.env(); load("data/raw/florida_hourly.RData", e); Y = e$Y; coord.utm = e$coord.utm
pwm.gpd = function(y){ y = sort(y); n = length(y); p = (seq_len(n) - 0.35)/n; a0 = mean(y); a1 = mean((1 - p)*y); c(2 - a0/(a0 - 2*a1), 2*a0*a1/(a0 - 2*a1)) }
to.pareto = function(y){ n = length(y); Fe = rank(y, ties.method = "average")/(n + 1); thr = quantile(y[y > 0], 0.95, names = FALSE); ex = y > thr
    if(sum(ex) >= 30){ pr = pwm.gpd(y[ex] - thr); z = pmax(1 + pr[1]*(y[ex] - thr)/pr[2], 1e-300); Fe[ex] = 1 - pmax(mean(ex)*z^(-1/pr[1]), 0.1/(n + 1)) }
    1/(1 - Fe) }
wet = Y > 0; Z = apply(Y, 2, to.pareto); Z[!wet] = 0; rm(Y); invisible(gc()); D = ncol(Z)
lp = function(Z, p){ m = apply(Z, 1, max); r = if(is.infinite(p)) m else m*rowSums((Z/m)^p)^(1/p); r[!is.finite(r)] = 0; r }
r0 = rowSums(Z)/D; p.vals = c(1, 10, Inf)
u = sapply(p.vals, function(p) quantile(lp(Z, p)/(if(is.infinite(p)) 1 else D^(1/p)), 0.95, names = FALSE, type = 1))
idx = lapply(u, function(uu) which(r0 > uu)); stopifnot(all(idx[[2]] %in% idx[[1]]), all(idx[[3]] %in% idx[[1]]))
logf("Florida: D = %d, %d hours; u_p = %s; events %s", D, nrow(Z), paste(signif(u, 5), collapse = ", "), paste(sapply(idx, length), collapse = ", "))
loc.km = apply(coord.utm/1000, 2, function(x) x - median(x)); colnames(loc.km) = c("x", "y")
centres.km = as.matrix(expand.grid(quantile(loc.km[,1], c(0.2, 0.8)), quantile(loc.km[,2], c(0.2, 0.8))))   # kernel centres of the first version
dc = as.matrix(dist(centres.km)); diag(dc) = Inf; sigma.B = median(apply(dc, 1, min))                        # centre spacing
ref.sites = sapply(list(c(0.25, 0.25), c(0.25, 0.75)), function(pr){ target = c(quantile(loc.km[,1], pr[1]), quantile(loc.km[,2], pr[2]))
    which.min(colSums((t(loc.km) - target)^2)) })                                                            # reference blocks
emp.theta = function(i, j, uu = 100) 2 - 2*sum(Z[,i] > uu & Z[,j] > uu)/(sum(Z[,i] > uu) + sum(Z[,j] > uu))
set.seed(1); pairs = t(replicate(2000, sample(D, 2)))
emp.ref = sapply(ref.sites, function(j) sapply(1:D, function(i) if(i == j) 1 else emp.theta(i, j)))
emp.pairs = apply(pairs, 1, function(q) emp.theta(q[1], q[2]))
ev = new.env(); load("data/legacy/application_florida_5km_missing_spectral.RData", ev)
br.v2 = lapply(sprintf("p=%s,q=0.95", p.vals), function(k) list(par = ev$res.spectral[[k]]$br$par[1:4], value = ev$res.spectral[[k]]$br$value))
names(br.v2) = paste0("p", p.vals)
bases = lapply(k.vals, function(k){ B = tprs.basis(loc.km, k); check.basis(B); B }); names(bases) = k.vals
bases.nl = lapply(k.vals.nl, function(k){ B = nl.basis(loc.km, k); check.basis(B); B }); names(bases.nl) = k.vals.nl
saveRDS(list(X = Z[idx[[1]],], hours = idx[[1]], bases = bases, bases.nl = bases.nl, sel = lapply(idx, function(i) match(i, idx[[1]])), p.vals = p.vals, u = u, loc.km = loc.km,
             loc.unit = 60, centres.km = centres.km, sigma.B.km = sigma.B, ref.sites = ref.sites, emp.ref = emp.ref, pairs = pairs, emp.pairs = emp.pairs,
             br.v2 = br.v2, note = "X: unit-Pareto hourly totals (0 = dry, treated as missing) of the r_0 > u_1 events; sel[[k]]: rows used for p.vals[k]; br.v2: BR fits of the first version, used as starting values (lambda in 60 km units, mean nll)"),
        "data/florida.rds", compress = "xz")
logf("Florida: TPRS bases k = %s, non-linear k = %s; written data/florida.rds", paste(k.vals, collapse = ", "), paste(k.vals.nl, collapse = ", "))

### Red Sea, all cells: needs data/raw/data_application.RData (not in the repository) ###
if(!file.exists("data/raw/data_application.RData")) quit(save = "no")
e = new.env(); load("data/raw/data_application.RData", e)
L = e$loc.sub.trans; M = e$maxima.frechet; D = ncol(M)
basis.sites = unlist(lapply(quantile(L[,1], seq(0.1, 0.9, length.out = 5)), function(x){ i = abs(L[,1] - x) < 5
    which(i)[which.min(abs(L[i,2] - median(L[i,2])))] }))                                                      # kernel centres of the first version
dc = e$distmat[basis.sites, basis.sites]; diag(dc) = Inf; sigma.B = median(apply(dc, 1, min))
ev = sort(which(rowMeans(M) > 10))
ref.sites = basis.sites[c(2, 4)]
suppressMessages(library(Matrix)); ee = new.env(); load("data/legacy/extcoef_application_RedSea_MaxStable.RData", ee)
EC = as.matrix(ee$empirical.extcoef.mat); EC[lower.tri(EC)] = t(EC)[lower.tri(EC)]
set.seed(1); pairs = t(replicate(2000, sample(D, 2)))
bases = lapply(k.vals, function(k){ B = tprs.basis(L, k); check.basis(B); B }); names(bases) = k.vals
bases.nl = lapply(k.vals.nl, function(k){ B = nl.basis(L, k); check.basis(B); B }); names(bases.nl) = k.vals.nl
saveRDS(list(X = M[ev,], Z = M, events = ev, u = 10, loc.km = L, bases = bases, bases.nl = bases.nl, lonlat = e$loc.sub, loc.unit = 100, basis.sites = basis.sites,
             dist.centres.km = t(e$distmat[basis.sites,]), sigma.B.km = sigma.B, ref.sites = ref.sites, emp.ref = EC[, ref.sites], pairs = pairs,
             emp.pairs = EC[pairs], note = "X: unit Frechet annual maxima of the events with mean > 10; dist.centres.km: distances (distmat) of all sites to the 5 kernel centres; Z: unit Frechet annual maxima of all years (block spectral likelihood)"),
        "data/redsea.rds", compress = "xz")
logf("Red Sea: D = %d, %d events (mean > 10); TPRS bases k = %s, non-linear k = %s; written data/redsea.rds", D, length(ev), paste(k.vals, collapse = ", "), paste(k.vals.nl, collapse = ", "))
