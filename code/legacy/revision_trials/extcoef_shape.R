## Extremal coefficients of all pairs of sites for the fits with local and graph-Laplacian bases.
source("code/R/utils.R"); source("code/R/model.R")
ncores = as.integer(commandArgs(TRUE)[1]); if(is.na(ncores)) ncores = 6
final = Sys.getenv("EXTCOEF_SET") == "final"; out.dir = if(final) "results/extcoef_fitted" else "results/legacy/extcoef_shape"; dir.create(out.dir, showWarnings = FALSE)
out = character(0); say = function(...){ s = sprintf(...); cat(s, "\n"); out <<- c(out, s) }

## fitted coefficients of all pairs for one saved fit (lap / local / nl basis; shifted to xi(s_c) = 1 when the fit used anchor 'centre')
fitted.all = function(r, d){ loc = d$loc.km/d$loc.unit; D = nrow(loc); ib = 4 + seq_len(r$K)
    B = switch(r$basis, local = local.basis(d$loc.km, r$k), lap = lap.basis(d$loc.km, r$k), nl = d$bases.nl[[as.character(r$k)]])
    if(identical(r$anchor, "centre")) B = sweep(B, 2, B[r$anchor.site, ])
    stopifnot(r$basis %in% c("lap", "local", "nl"), r$level == "one", ncol(B) == r$K)
    G = function(q) vario.aniso(loc, q[1], q[2], q[3], q[4])
    Gs = G(r$sbr$q); xs = 1 + c(B %*% r$sbr$q[ib])
    S = matrix(1, D, D); rows = parallel::mclapply(1:(D - 1), function(i){ j = (i + 1):D; mapply(function(g, x) theta.pair(g, xs[i], x), Gs[i, j], xs[j]) }, mc.cores = ncores)
    for(i in 1:(D - 1)){ S[i, (i + 1):D] = rows[[i]]; S[(i + 1):D, i] = rows[[i]] }
    list(BR = 2*pnorm(sqrt(G(r$br$q)/2)), limit = if(!is.null(r$limit$q)) 2*pnorm(sqrt(scale.vario(G(r$limit$q), c(B %*% r$limit$q[ib]))/2)), sBR = S, xi = xs) }   # limit: Florida p = 1 has none
score.all = function(M){ D = nrow(M$emp)
    do.call(rbind, lapply(1:D, function(j){ s = setdiff(which(pmin(M$BR[, j], M$sBR[, j]) < 1.95), j)
        e = M$emp[s, j]; db = abs(M$BR[s, j] - e); ds = abs(M$sBR[s, j] - e); dl = if(is.null(M$limit)) NA else abs(M$limit[s, j] - e)
        data.frame(site = j, n = length(s), gain = mean(db - ds), win = mean(ds < db), sep = mean(abs(M$sBR[s, j] - M$BR[s, j])), gain.lim = mean(dl - ds),
                   gain.all = mean(abs(M$BR[-j, j] - M$emp[-j, j]) - abs(M$sBR[-j, j] - M$emp[-j, j]))) })) }
run = function(name, f, d, emp){ if(!file.exists(f)){ say("%s: no fit yet (%s)", name, f); return(invisible(NULL)) }
    r = readRDS(f); if(is.null(r$sbr$q)){ say("%s: sBR not finished (%s)", name, f); return(invisible(NULL)) }
    t0 = proc.time()[3]; M = c(list(emp = emp), fitted.all(r, d))
    if(!is.null(r$theta)) for(k in seq_along(r$theta$ref.sites)){ j = r$theta$ref.sites[k]                 # reproduces the saved maps
        stopifnot(max(abs(M$sBR[, j] - r$theta$maps[[k]][, "sBR"])) < 1e-8, max(abs(M$BR[, j] - r$theta$maps[[k]][, "BR"])) < 1e-8) }
    M$score = score.all(M); M$ref.sites = d$ref.sites; saveRDS(M, file.path(out.dir, paste0(name, ".rds")))
    sc = M$score; o = order(-sc$gain.all)
    say("%s (%d sites, %.0f s): xi %.2f..%.2f; sBR closer than BR (all other sites) for %d reference sites (%d inside the contours); median |sBR - BR| %.4f",
        name, nrow(sc), proc.time()[3] - t0, min(M$xi), max(M$xi), sum(sc$gain.all > 0), sum(sc$gain > 0), median(sc$sep))
    for(i in head(o, 8)) say("  site %3d: gain.all %.4f, gain %.4f, win %.2f, sep %.4f, vs limit %.4f, %d sites in the contours",
                             sc$site[i], sc$gain.all[i], sc$gain[i], sc$win[i], sc$sep[i], sc$gain.lim[i], sc$n[i])
    invisible(M) }

d = readRDS("data/florida.rds"); emp.fl = readRDS("results/legacy/extcoef_allrefs/florida_pInf.rds")$emp
stopifnot(max(abs(emp.fl[, d$ref.sites] - d$emp.ref)) < 1e-12)
fl.k = if(final) 14 else 40; fl.dir = if(final) "results/florida" else "results/legacy/app_shape_full"; rs.dir = if(final) "results/redsea" else "results/legacy/app_shape_full"
for(p in c("1", "10", "Inf")) run(sprintf("florida_p%s_k%d", p, fl.k), sprintf("%s/florida_p%s_k%d.rds", fl.dir, p, fl.k), d, emp.fl)
d = readRDS("data/redsea_sub_gev.rds"); emp.rs = readRDS("results/legacy/extcoef_allrefs/redsea_sub_gev_k5.rds")$emp
stopifnot(max(abs(emp.rs[, d$ref.sites] - d$emp.ref)) < 1e-12)
for(b in c("redsea_sub_gev", "redsea_sub_gev_block60_u10o", "redsea_sub_gev_pairwise50"))
    run(paste0(b, "_k20"), sprintf("%s/%s_k20.rds", rs.dir, b), d, emp.rs)
writeLines(out, file.path(out.dir, "scores.txt"))
