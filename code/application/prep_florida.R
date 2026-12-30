## Florida: from hourly rainfall on 486 blocks to the events used in the fits, data/florida.rds.
## Margins: empirical distribution function with a generalised Pareto tail above the 95% quantile of the positive values, on the unit Pareto
## scale; dry hours are missing (0). Events: r_0(X) > u_p, the 95% quantile of r_p(X), for p = 1, 10, Inf. Loading basis: the 11 non-linear
## functions of the thin-plate regression spline basis of rank 14 over the blocks.
## Needs data/raw/florida_hourly.RData (not in the repository).
##   Rscript code/application/prep_florida.R
source("code/R/basis.R"); old = readRDS("data/florida.rds")                                      # for the starting values of the BR fits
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
cat(sprintf("Florida: D = %d, %d hours; u_p = %s; events %s", D, nrow(Z), paste(signif(u, 5), collapse = ", "), paste(sapply(idx, length), collapse = ", ")), "\n")
loc.km = apply(coord.utm/1000, 2, function(x) x - median(x)); colnames(loc.km) = c("x", "y")
ref.sites = sapply(list(c(0.25, 0.25), c(0.25, 0.75)), function(pr){ target = c(quantile(loc.km[,1], pr[1]), quantile(loc.km[,2], pr[2]))
    which.min(colSums((t(loc.km) - target)^2)) })                                                            # reference blocks
saveRDS(list(X = Z[idx[[1]],], hours = idx[[1]], p.vals = p.vals, sel = lapply(idx, function(i) match(i, idx[[1]])), u = u, loc.km = loc.km, loc.unit = 60, basis = thin.plate(loc.km, 14),
             br.start = old$br.start, ref.sites = ref.sites), "data/florida.rds", compress = "xz")
