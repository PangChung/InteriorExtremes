## Fitted bivariate extremal coefficients (BR and sBR) for all pairs of sites, from the fits in results/florida and results/redsea, and a
## comparison with the empirical coefficients at every reference site. Writes results/extcoef_fitted/<fit>.rds and scores.txt.
##   Rscript code/application/extcoef_fitted.R [ncores]
## Comparison at reference site j, over the sites s with min(theta_BR, theta_sBR) < 1.95:
##   gain = mean of |theta_BR - emp| - |theta_sBR - emp| (gain.all: over all other sites), win = proportion of sites where sBR is closer,
##   sep = mean of |theta_sBR - theta_BR|.
source("code/R/utils.R"); source("code/R/model.R")
ncores = as.integer(commandArgs(TRUE)[1]); if(is.na(ncores)) ncores = 6
out.dir = "results/extcoef_fitted"; dir.create(out.dir, showWarnings = FALSE, recursive = TRUE)
out = character(0); say = function(...){ s = sprintf(...); cat(s, "\n"); out <<- c(out, s) }
fitted.all = function(r, d){ loc = d$loc.km/d$loc.unit; D = nrow(loc)
    B = if(r$basis == "lap") lap.basis(d$loc.km, r$k) else d$bases.nl[[as.character(r$k)]]; stopifnot(ncol(B) == r$K, r$level == "one")
    G = function(q) vario.aniso(loc, q[1], q[2], q[3], q[4]); Gs = G(r$sbr$q); xi = 1 + c(B %*% r$sbr$q[4 + seq_len(r$K)])
    S = matrix(1, D, D); rows = mc.check(parallel::mclapply(1:(D - 1), function(i){ j = (i + 1):D; mapply(function(g, x) theta.pair(g, xi[i], x), Gs[i, j], xi[j]) }, mc.cores = ncores))
    for(i in 1:(D - 1)){ S[i, (i + 1):D] = rows[[i]]; S[(i + 1):D, i] = rows[[i]] }
    list(BR = 2*pnorm(sqrt(G(r$br$q)/2)), sBR = S, xi = xi) }
score.all = function(M) do.call(rbind, lapply(seq_len(nrow(M$emp)), function(j){ s = setdiff(which(pmin(M$BR[, j], M$sBR[, j]) < 1.95), j)
    db = abs(M$BR[, j] - M$emp[, j]); ds = abs(M$sBR[, j] - M$emp[, j])
    data.frame(site = j, n = length(s), gain = mean((db - ds)[s]), win = mean((ds < db)[s]), sep = mean(abs(M$sBR[s, j] - M$BR[s, j])), gain.all = mean(db[-j]) - mean(ds[-j])) }))
run = function(name, f, d, emp){ r = readRDS(f); M = c(list(emp = emp), fitted.all(r, d)); M$score = sc = score.all(M); M$ref.sites = d$ref.sites
    saveRDS(M, file.path(out.dir, paste0(name, ".rds")))
    say("%s (%d sites): xi %.2f..%.2f; sBR closer than BR over all other sites for %d reference sites (%d inside the contours); median |sBR - BR| %.4f",
        name, nrow(sc), min(M$xi), max(M$xi), sum(sc$gain.all > 0), sum(sc$gain > 0), median(sc$sep)) }
d = readRDS("data/florida.rds"); emp = readRDS("results/extcoef_empirical/florida.rds")
for(p in c("1", "10", "Inf")) run(sprintf("florida_p%s_k14", p), sprintf("results/florida/florida_p%s_k14.rds", p), d, emp)
d = readRDS("data/redsea_sub_gev.rds"); emp = readRDS("results/extcoef_empirical/redsea.rds")
for(b in c("redsea_sub_gev", "redsea_sub_gev_block60_u10o", "redsea_sub_gev_pairwise50")) run(paste0(b, "_k20"), sprintf("results/redsea/%s_k20.rds", b), d, emp)
writeLines(out, file.path(out.dir, "scores.txt"))
