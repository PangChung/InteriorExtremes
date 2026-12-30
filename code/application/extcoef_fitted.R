## Bivariate extremal coefficients of the BR and sBR fits for all pairs of sites, with the empirical coefficients: results/extcoef_fitted/<fit>.rds.
##   Rscript code/application/extcoef_fitted.R [ncores]
source("code/R/utils.R"); source("code/R/model.R"); ncores = as.integer(commandArgs(TRUE)[1]); if(is.na(ncores)) ncores = 6
dir.create("results/extcoef_fitted", showWarnings = FALSE, recursive = TRUE)
run = function(name, file, d, K, emp){ r = readRDS(file); loc = d$loc.km/d$loc.unit; D = nrow(loc); G = function(q) vario.aniso(loc, q[1], q[2], q[3], q[4]); Gs = G(r$sbr$q); xi = 1 + c(K %*% r$sbr$q[-(1:4)])
    rows = mc.check(parallel::mclapply(1:(D - 1), function(i){ j = (i + 1):D; mapply(function(g, x) theta.pair(g, xi[i], x), Gs[i, j], xi[j]) }, mc.cores = ncores))
    S = matrix(1, D, D); for(i in 1:(D - 1)){ S[i, (i + 1):D] = rows[[i]]; S[(i + 1):D, i] = rows[[i]] }
    saveRDS(list(emp = emp, BR = 2*pnorm(sqrt(G(r$br$q)/2)), sBR = S), sprintf("results/extcoef_fitted/%s.rds", name)); cat(name, "\n") }
d = readRDS("data/florida.rds"); emp = readRDS("results/extcoef_empirical/florida.rds"); for(p in c("1", "10", "Inf")) run(p, sprintf("results/florida/florida_p%s.rds", p), d, d$basis, emp)
d = readRDS("data/redsea_sub_gev.rds"); emp = readRDS("results/extcoef_empirical/redsea.rds"); K = lap.basis(d$loc.km, 20)
for(l in c("spectral", "block", "pairwise")) run(l, sprintf("results/redsea/redsea_%s.rds", if(l == "block") "block60_u10" else l), d, K, emp)
