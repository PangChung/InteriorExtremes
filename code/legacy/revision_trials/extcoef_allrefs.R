## Extremal coefficients of all pairs of sites for the thin-plate fits selected by information criteria.
source("code/R/utils.R"); source("code/R/model.R")
ncores = as.integer(commandArgs(TRUE)[1]); if(is.na(ncores)) ncores = 6
out.dir = "results/legacy/extcoef_allrefs"; dir.create(out.dir, showWarnings = FALSE)
out = character(0); say = function(...){ s = sprintf(...); cat(s, "\n"); out <<- c(out, s) }

## fitted coefficients of all pairs for one saved fit
fitted.all = function(r, d){ loc = d$loc.km/d$loc.unit; B = d$bases.nl[[as.character(r$k)]]; ib = 4 + seq_len(r$K); D = nrow(loc)
    stopifnot(r$basis == "nl", r$level == "one")
    G = function(q) vario.aniso(loc, q[1], q[2], q[3], q[4])
    Gs = G(r$sbr$q); xs = 1 + c(B %*% r$sbr$q[ib])
    S = matrix(1, D, D); rows = parallel::mclapply(1:(D - 1), function(i){ j = (i + 1):D; mapply(function(g, x) theta.pair(g, xs[i], x), Gs[i, j], xs[j]) }, mc.cores = ncores)
    for(i in 1:(D - 1)){ S[i, (i + 1):D] = rows[[i]]; S[(i + 1):D, i] = rows[[i]] }
    list(BR = 2*pnorm(sqrt(G(r$br$q)/2)), limit = 2*pnorm(sqrt(scale.vario(G(r$limit$q), c(B %*% r$limit$q[ib]))/2)), sBR = S) }
score.all = function(M){ D = nrow(M$emp)
    do.call(rbind, lapply(1:D, function(j){ s = setdiff(which(pmin(M$BR[, j], M$sBR[, j]) < 1.95), j)
        e = M$emp[s, j]; db = abs(M$BR[s, j] - e); ds = abs(M$sBR[s, j] - e); dl = abs(M$limit[s, j] - e)
        data.frame(site = j, n = length(s), gain = mean(db - ds), win = mean(ds < db), sep = mean(abs(M$sBR[s, j] - M$BR[s, j])), gain.lim = mean(dl - ds),
                   gain.all = mean(abs(M$BR[-j, j] - M$emp[-j, j]) - abs(M$sBR[-j, j] - M$emp[-j, j]))) })) }
run = function(name, r, d, emp){ t0 = proc.time()[3]; M = c(list(emp = emp), fitted.all(r, d))
    if(!is.null(r$theta)) for(k in seq_along(r$theta$ref.sites)){ j = r$theta$ref.sites[k]                 # reproduces the saved maps
        stopifnot(max(abs(M$sBR[, j] - r$theta$maps[[k]][, "sBR"])) < 1e-8, max(abs(M$BR[, j] - r$theta$maps[[k]][, "BR"])) < 1e-8) }
    M$score = score.all(M); M$ref.sites = d$ref.sites; saveRDS(M, file.path(out.dir, paste0(name, ".rds")))
    sc = M$score; o = order(-sc$gain); cur = match(d$ref.sites, sc$site)
    say("%s (%d sites, %.0f s): gain > 0 at %d sites (%.0f%%); median gain %.4f, median win %.2f, median sep %.4f", name, nrow(sc), proc.time()[3] - t0,
        sum(sc$gain > 0), 100*mean(sc$gain > 0), median(sc$gain), median(sc$win), median(sc$sep))
    say("  current reference sites %s: rank %s of %d by gain (gain %s, win %s, sep %s)", paste(d$ref.sites, collapse = ", "), paste(match(cur, o), collapse = ", "), nrow(sc),
        paste(sprintf("%.4f", sc$gain[cur]), collapse = ", "), paste(sprintf("%.2f", sc$win[cur]), collapse = ", "), paste(sprintf("%.4f", sc$sep[cur]), collapse = ", "))
    for(i in head(o, 10)) say("  site %3d: gain %.4f (all sites %.4f), win %.2f, sep %.4f, vs limit %.4f, %d sites in the contours",
                             sc$site[i], sc$gain[i], sc$gain.all[i], sc$win[i], sc$sep[i], sc$gain.lim[i], sc$n[i])
    invisible(M) }

### Florida: empirical coefficients of all pairs from all hours (as in code/application/prep_data.R) ###
d = readRDS("data/florida.rds")
e = new.env(); load("data/legacy/florida_agg/hourly_b3.RData", e); Y = e$Y; rm(e)
pwm.gpd = function(y){ y = sort(y); n = length(y); p = (seq_len(n) - 0.35)/n; a0 = mean(y); a1 = mean((1 - p)*y); c(2 - a0/(a0 - 2*a1), 2*a0*a1/(a0 - 2*a1)) }
to.pareto = function(y){ n = length(y); Fe = rank(y, ties.method = "average")/(n + 1); thr = quantile(y[y > 0], 0.95, names = FALSE); ex = y > thr
    if(sum(ex) >= 30){ pr = pwm.gpd(y[ex] - thr); z = pmax(1 + pr[1]*(y[ex] - thr)/pr[2], 1e-300); Fe[ex] = 1 - pmax(mean(ex)*z^(-1/pr[1]), 0.1/(n + 1)) }
    1/(1 - Fe) }
wet = Y > 0; Z = apply(Y, 2, to.pareto); Z[!wet] = 0; rm(Y, wet); invisible(gc())
E = Matrix::Matrix(1*(Z > 100), sparse = TRUE); rm(Z); invisible(gc()); C = as.matrix(Matrix::crossprod(E)); ne = diag(C)
emp.fl = 2 - 2*C/outer(ne, ne, "+"); diag(emp.fl) = 1
stopifnot(max(abs(emp.fl[, d$ref.sites] - d$emp.ref)) < 1e-12)
sel = c(p1 = "florida_p1_k14", p10 = "florida_p10_k10", pInf = "florida_pInf_k10")   # the former results/tables_simulation/selected.rds; only the empirical matrices are used downstream
for(p in c("p1", "p10", "pInf")) run(paste0("florida_", p), readRDS(file.path("results/florida", paste0(sel[[p]], ".rds"))), d, emp.fl)

### Red Sea: empirical coefficients on the GEV covariate margins (as in code/application/prep_redsea_sub.R) ###
d = readRDS("data/redsea_sub_gev.rds"); Z = d$Z; D = ncol(Z)
emp.rs = sapply(1:D, function(j) pmin(2, pmax(1, 1/colMeans(1/pmax(Z, Z[, j]))))); diag(emp.rs) = 1
stopifnot(max(abs(emp.rs[, d$ref.sites] - d$emp.ref)) < 1e-12)
for(b in c(spectral = "redsea_sub_gev", block = "redsea_sub_gev_block60_u10o", pairwise = "redsea_sub_gev_pairwise50"))
    run(paste0(b, "_k5"), readRDS(file.path("results/redsea_checks", paste0(b, "_k5.rds"))), d, emp.rs)
writeLines(out, file.path(out.dir, "scores.txt"))
