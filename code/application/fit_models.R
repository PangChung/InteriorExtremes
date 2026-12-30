## Fits of the Brown-Resnick (BR) and skewed Brown-Resnick (sBR) models of Section 6, with standard errors.
## Semivariogram gamma(h) = (||V h||/lambda)^vartheta with angle zeta and ratio m; loading xi(s) = 1 + sum_j b_j K_j(s).
##   app = 'florida'   risk functional p = 1, 10, Inf; spectral likelihood; 11 thin-plate functions
##   app = 'redsea'    lik = 'spectral' (u = 5), 'block' (windows of side w km centred at every cell, threshold u) or 'pairwise' (pairs at most
##                     50 km apart); 20 graph-Laplacian functions. Defaults of the block likelihood: w = 60 km, three times the grid
##                     spacing, and u = min(n/3, 20), rounded, for the n = 31 years.
## stage: 'br', 'sbr' (fits) and 'se' (standard errors: Florida, sandwich with storms as clusters and inverse observed information; Red Sea,
## delete-one-year jackknife). Every stage is saved in results/<app>/ and skipped when it exists.
##   Rscript code/application/fit_models.R "app='florida'" p=1 ncores=48
##   Rscript code/application/fit_models.R "app='redsea'" "lik='block'" ncores=12
##   Rscript code/application/fit_models.R "app='redsea'" "lik='block'" w=80 "stage=c('br','se')" ncores=12        (stability of the block fits)
source("code/R/utils.R"); src()
A = parse.args(list(app = "florida", p = 1, lik = "spectral", w = 60, u = NA, stage = c("br", "sbr", "se"), nstart = NA, ncores = 4, out.dir = "", max.hours = Inf))
timer = make.timer(A$max.hours); if(!nzchar(A$out.dir)) A$out.dir = file.path("results", A$app); dir.create(A$out.dir, recursive = TRUE, showWarnings = FALSE)

### data and log-likelihood terms ll(G, xi) ###
if(A$app == "florida"){ d = readRDS("data/florida.rds"); k = match(A$p, d$p.vals); rows = d$sel[[k]]; X = d$X[rows,]/d$u[k]; K = d$basis; name = sprintf("florida_p%s", A$p)
    unit = cumsum(c(1, diff(d$hours[rows]) > 24))                                                # storms: events less than 24 hours apart
    br.start = list(d$br.start[[k]], c(0.2, 1.2, 0, 1)); lik.cores = if(nrow(X) >= 200) A$ncores else 1; ll = make.ll(X, X > 0, lik.cores)
} else { d = readRDS("data/redsea_sub_gev.rds"); K = lap.basis(d$loc.km, 20); br.start = list(c(0.65, 1.16, 0.7, 1.14), c(0.6, 1.2, 0, 1)); lik.cores = 1
    if(A$lik == "block"){ if(is.na(A$u)) A$u = round(min(nrow(d$Z)/3, 20)); B = tile.blocks(d$loc.km, A$w); br.start = c(br.start, list(c(block.lag(d$loc.km, B)/d$loc.unit, 1, 0, 1))) }
    if(A$lik == "pairwise"){ h = as.matrix(dist(d$loc.km)); P = which(upper.tri(h) & h <= 50, arr.ind = TRUE) }
    ll.years = function(i) switch(A$lik, spectral = make.ll(d$Z[i[rowMeans(d$Z[i,]) > d$u],]/d$u), block = make.ll.block(block.data(d$Z[i,], B, A$u)), pairwise = make.ll.pair(d$Z[i,], P))
    years = seq_len(nrow(d$Z)); ll = ll.years(years); name = if(A$lik == "block") sprintf("redsea_block%g_u%g", A$w, A$u) else paste0("redsea_", A$lik)
    unit = switch(A$lik, spectral = which(rowMeans(d$Z) > d$u), block = block.data(d$Z, B, A$u)$row, pairwise = years) }        # year of each term
if(is.na(A$nstart)) A$nstart = if(A$app == "redsea") 5 else 1                                   # random starting values of b
loc = d$loc.km/d$loc.unit; D = nrow(loc); J = ncol(K); n = length(unit); ib = 4 + seq_len(J)

### models: q = (lambda, vartheta, zeta, m), followed by b for the sBR model ###
lb = c(0.01, 0.01, -pi/2, 0.01, rep(-Inf, J)); ub = c(Inf, 1.99, pi/2, 100, rep(Inf, J)); is.br = function(q) length(q) == 4
model = function(q) list(Gam = vario.aniso(loc, q[1], q[2], q[3], q[4]), xi = if(is.br(q)) rep(0, D) else 1 + c(K %*% q[ib]))
terms.of = function(q, ll, mod = model){ M = mod(q); ll(scale.vario(M$Gam, M$xi), M$xi) }
objective = function(ll, mod = model) function(q){ if(any(q < lb[seq_along(q)] | q > ub[seq_along(q)])) return(Inf); v = terms.of(q, ll, mod); if(all(is.finite(v))) -mean(v) else Inf }
canon = function(q){ if(abs(q[3]) > pi/4) q[c(1, 3, 4)] = c(q[1]/q[4], q[3] - sign(q[3])*pi/2, 1/q[4]); q }     # the same semivariogram with |zeta| <= pi/4
to.km = function(q){ q[1] = q[1]*d$loc.unit; setNames(q, c("lambda", "vartheta", "zeta", "m", paste0("b", seq_len(J)))[seq_along(q)]) }

file = file.path(A$out.dir, paste0(name, ".rds")); res = if(file.exists(file)) readRDS(file) else list(name = name, n = n, units = length(unique(unit)), D = D, J = J)
best = function(fits){ z = fits[[which.min(sapply(fits, `[[`, "value"))]]; q = canon(z$par); list(q = q, par = to.km(q), value = objective(ll)(q)) }
logf("%s: %d terms, %d storms or years, %d sites", name, n, res$units, D)
if("br" %in% A$stage && is.null(res$br)){ res$br = best(lapply(br.start, fit.br, obj = objective(ll), n.obs = n)); saveRDS(res, file); logf("BR: log-likelihood %.2f; %s", -n*res$br$value, fmt.par(res$br$par)) }
if("sbr" %in% A$stage && is.null(res$sbr)){ timer$up("sBR fit")
    res$sbr = best(lapply(seq_len(A$nstart), function(i) fit.sbr(objective(ll), objective(ll, function(q) start.model(model(q))), c(res$br$q, rep(0, J)), ib, lb, ub, n, seed = 20261206 + i,
                                                                 n.restart = 10, ncores = if(lik.cores > 1) 1 else A$ncores)))
    saveRDS(res, file); logf("sBR: log-likelihood %.2f (%.2f above BR); %s", -n*res$sbr$value, n*(res$br$value - res$sbr$value), fmt.par(res$sbr$par)) }

### standard errors ###
if("se" %in% A$stage && is.null(res$se)){ timer$up("standard errors"); mods = intersect(c("br", "sbr"), names(res))
    if(A$app == "florida"){ se = lapply(res[mods], function(z){ f = function(q) terms.of(q, ll); S = rowsum(numDeriv::jacobian(f, z$q, method = "simple"), unit)
            Hi = solve(numDeriv::hessian(function(q) sum(f(q)), z$q, method.args = list(r = 4))); list(sandwich = to.km(sqrt(diag(Hi %*% crossprod(S) %*% Hi))), hessian = to.km(sqrt(diag(-Hi)))) })
        res$se = list(sandwich = lapply(se, `[[`, "sandwich"), hessian = lapply(se, `[[`, "hessian"))
    } else { ## one refit without each year that contributes to the likelihood
        refit = function(j) lapply(res[mods], function(z){ o = objective(ll.years(setdiff(years, j))); canon(restart(function(q) nm.run(o, q), list(par = z$q, value = o(z$q)), n - 1, 10)$par) })
        out = setdiff(years, unique(unit)); use = if(A$lik == "spectral") setdiff(years, out) else years
        res$jackknife = mc.check(parallel::mclapply(use, function(j) if(j %in% out) lapply(res[mods], `[[`, "q") else refit(j), mc.cores = A$ncores, mc.preschedule = FALSE)); m = length(use)
        res$se = lapply(setNames(nm = mods), function(k){ Q = t(sapply(res$jackknife, function(z) to.km(z[[k]]))); sqrt((m - 1)/m*colSums(sweep(Q, 2, colMeans(Q))^2)) }) }
    saveRDS(res, file); logf("standard errors saved in %s", file) }
