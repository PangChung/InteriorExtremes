## Fits of the BR and sBR models to the Florida rainfall and Red Sea temperature data.
## Model: gamma(h) = (||V h||/lambda)^vartheta (anisotropic, angle zeta, ratio m); loading xi(s) = xibar + sum_j b_j K_j(s).
## Data: app = 'florida' (data/florida.rds, risk functional p = 1, 10, Inf) or 'redsea' (data = the data file).
## Likelihood (lik): 'spectral'; Red Sea also 'block' (block spectral, windows of tile.km km centred at every site, threshold u.block;
##   tile.km = 0 reads both from the file `choice` written by block_size.R) and 'pairwise' (pairs within pair.km km).
## Loading basis: 'nl' = non-linear part of a thin-plate regression spline basis of rank k (Florida: k = 14);
##   'lap' = the k smoothest graph-Laplacian functions of the sites (Red Sea: k = 20); 'tprs' and 'local' are not used in the paper.
## Mean loading (level): fixed at 1 ('one', as in the paper) or 0 ('zero'), or estimated ('free'). anchor = 'centre' fixes the
##   loading at the central site instead of its mean (not used in the paper).
## Search (opt): 'surrogate' = search.surrogate of code/R/optimise.R from nseed starts; 'nm' = the three-step Nelder-Mead search.
## Stages (each is saved when finished and skipped when rerun):
##   br, sbr   Brown-Resnick and sBR fits
##   limit     Brown-Resnick limit as xibar -> Inf, with semivariogram gamma + (xi_i - xi_j)^2/2
##   profile   profile log-likelihood in xibar (level = 'free')
##   se        Florida: sandwich (storms as clusters) and inverse observed information; Red Sea: delete-one jackknife
##   theta     fitted and empirical extremal coefficients (needs limit)
##   clic, loo composite-likelihood information criterion (Florida); leave-one-out log score (Red Sea, after se)
## k = 0 uses the finished rank with the best criterion `select`. Output: <out.dir>/<data>[_block..|_pairwise..]_k<k>.rds.
##   Rscript code/application/run_app.R "app='florida'" p=1 k=14 ncores=48 "stage=c('br','sbr','se')" "out.dir='results/florida'"
##   Rscript code/application/run_app.R "app='redsea'" "data='data/redsea_sub_gev.rds'" "basis='lap'" k=20 nseed=5 "lik='block'" tile.km=0 \
##     "choice='results/redsea_checks/redsea_sub_gev_blocksize.rds'" "stage=c('br','sbr','se','loo')" "out.dir='results/redsea'"
source("code/R/utils.R"); src()
A = parse.args(list(app = "florida", p = 10, k = 5, ncores = as.integer(Sys.getenv("PBS_NCPUS", "4")), stage = c("br", "sbr", "limit", "profile", "se", "theta"),
                    dir = "both", ndir = 12, maxit = 1000, n.polish = 10, L.xi = 1000, out.dir = "results/app", max.hours = Inf, seed = 20261207,
                    level = "one", ref.dir = "", opt = "surrogate", b.sd = 0.5, basis = "nl", select = "aic",
                    lik = "spectral", anchor = "none", nseed = 1, tile.km = 0, u.block = 10, overlap = TRUE, choice = "results/redsea_checks/redsea_sub_gev_blocksize.rds", data = "data/redsea_sub_gev.rds", pair.km = 50,
                    grid = c(-1000, -400, -100, -40, -20, -10, -6, -4, -3, -2, -1, -0.5, 0, 0.5, 1, 2, 3, 4, 6, 10)))
dir.create(A$out.dir, recursive = TRUE, showWarnings = FALSE); timer = make.timer(A$max.hours)

### data ###
if(A$app == "florida"){
    d = readRDS("data/florida.rds"); k = match(A$p, d$p.vals); rows = d$sel[[k]]; X = d$X[rows,]/d$u[k]; W = X > 0
    cl = cumsum(c(1, diff(d$hours[rows]) > 24)); loc = d$loc.km/d$loc.unit; base = sprintf("florida_p%s", A$p)
    br.starts = list(d$br.v2[[k]]$par, c(0.2, 1.2, 0, 1)); br.ref = d$br.v2[[k]]$value
} else {
    d = readRDS(A$data); X = d$X/d$u; W = NULL; cl = seq_len(nrow(X)); loc = d$loc.km/d$loc.unit; base = sub("\\.rds$", "", basename(A$data))
    br.starts = list(c(0.65, 1.16, 0.7, 1.14), c(0.6, 1.2, 0, 1)); br.ref = NA
}
block = A$lik == "block"; pair = A$lik == "pairwise"; if(!A$lik %in% c("spectral", "block", "pairwise")) stop("lik must be 'spectral', 'block' or 'pairwise'")
if(block){ if(A$app != "redsea") stop("lik = 'block' is implemented for the Red Sea (annual maxima of all years) only")
    if(nzchar(A$ref.dir)) stop("lik = 'block': no ref.dir (its fits use another likelihood)")
    if(A$tile.km == 0){ ch = readRDS(A$choice)$choice; A[c("tile.km", "u.block", "overlap")] = ch[c("tile.km", "u.block", "overlap")]
        logf("block size from %s: tiles of %g km%s, u = %g", A$choice, A$tile.km, if(A$overlap) " (overlapping)" else "", A$u.block) }
    Bs = tile.blocks(d$loc.km, A$tile.km, overlap = A$overlap); bd = block.data(d$Z, Bs, A$u.block); cl = bd$row; X = NULL
    base = sprintf("%s_block%g_u%g%s", base, A$tile.km, A$u.block, if(A$overlap) "o" else "")
    br.starts = c(br.starts, list(c(block.lag(loc, Bs), 1, 0, 1)))           # a start within the range of the blocks
    logf("block spectral likelihood: %d blocks of %g km (%d-%d sites, %d of %d sites covered), %d block-events in %d of %d years (u = %g)", length(Bs), A$tile.km,
         min(lengths(Bs)), max(lengths(Bs)), length(unique(unlist(Bs))), ncol(d$Z), bd$n, length(unique(cl)), nrow(d$Z), A$u.block) }
if(pair){ if(A$app != "redsea" || nzchar(A$ref.dir)) stop("lik = 'pairwise': Red Sea (annual maxima of all years) only, no ref.dir")
    Dk = as.matrix(dist(d$loc.km)); P = which(upper.tri(Dk) & Dk <= A$pair.km, arr.ind = TRUE); cl = seq_len(nrow(d$Z)); X = NULL
    base = sprintf("%s_pairwise%g", base, A$pair.km); logf("pairwise likelihood: %d pairs <= %g km, %d years", nrow(P), A$pair.km, nrow(d$Z)) }
## rank of the basis
fits.k = function(){ f = Sys.glob(file.path(A$out.dir, sprintf("%s_k*.rds", base))); f = f[grepl(sprintf("^%s_k[0-9]+\\.rds$", base), basename(f))]
    setNames(lapply(f, readRDS), as.integer(sub(".*_k([0-9]+)\\.rds$", "\\1", f))) }
crit.of = function(r){ v = switch(A$select, aic = r$aic[["sBR"]], clic = r$clic$sbr$clic, loo = -r$loo[["sbr"]]); if(is.null(v)) NA else v }
k = A$k; if(k == 0){ F = fits.k(); aic = sapply(F, crit.of)
    if(all(is.na(aic))) stop("k = 0: no finished sBR fits (", A$select, ") for ", base); k = as.integer(names(F))[which.min(aic)]
    logf("k = 0: sBR %s by rank %s -> k = %d", A$select, paste(sprintf("%s: %.1f", names(aic), aic), collapse = ", "), k) }
if(!A$basis %in% c("nl", "tprs", "local", "lap")) stop("basis must be 'nl', 'tprs', 'local' or 'lap'")
basis = if(A$basis == "local") local.basis(d$loc.km, k) else if(A$basis == "lap") lap.basis(d$loc.km, k) else (if(A$basis == "nl") d$bases.nl else d$bases)[[as.character(k)]]
if(is.null(basis) && A$basis == "tprs" && !is.null(d$bases.nl[[as.character(k)]])) basis = cbind(d$bases[["3"]], d$bases.nl[[as.character(k)]])   # x, y + nl
if(is.null(basis)) stop("no ", A$basis, " basis of rank ", k); name = sprintf("%s_k%d", base, k)
if(!A$anchor %in% c("none", "centre")) stop("anchor must be 'none' or 'centre'")
s.c = if(A$anchor == "centre") which.min(colSums((t(d$loc.km) - colMeans(d$loc.km))^2)) else NA; if(!is.na(s.c)) basis = sweep(basis, 2, basis[s.c,])
n = if(block) bd$n else if(pair) nrow(d$Z) else nrow(X); D = nrow(d$loc.km); K = ncol(basis); iv = 1:4; ib = 4 + 1:K; ic = 5 + K; is = c(ib, ic)
if(!A$level %in% c("free", "zero", "one")) stop("level must be 'free', 'zero' or 'one'"); fixed = A$level != "free"; lev0 = c(free = NA, zero = 0, one = 1)[[A$level]]
lev = function(q) if(fixed) lev0 else sinh(q[ic])                                                    # the level xibar
par.names = c("lambda", "vartheta", "zeta", "m", paste0("b", 1:K), "xibar")
lb = c(0.01, 0.01, -pi/2, 0.01, rep(-Inf, K), -asinh(A$L.xi)); ub = c(Inf, 1.99, pi/2, 100, rep(Inf, K), asinh(A$L.xi))
lik.cores = if(n >= 200 && !block) A$ncores else 1; dir.cores = if(lik.cores > 1) 1 else min(A$ncores, A$ndir)
gr.cores = if(lik.cores > 1) 1 else A$ncores                                                        # BFGS gradient of the sBR and limit searches
ll = if(block) make.ll.block(bd) else if(pair) make.ll.pair(d$Z, P) else make.ll(X, W, lik.cores)
Gam.of = function(q) vario.aniso(loc, q[1], q[2], q[3], q[4])
canon = function(q){ if(abs(q[3]) > pi/4) q[c(1,3,4)] = c(q[1]/q[4], q[3] - sign(q[3])*pi/2, 1/q[4]); q }   # same semivariogram
to.out = function(q, model){ o = rep(NA, ic); o[iv] = q[iv]; o[1] = o[1]*d$loc.unit                       # lambda in km
    if(model != "br") o[ib] = q[ib]; if(model == "sbr") o[ic] = lev(q); setNames(o, par.names) }
## per-event log intensities and objectives for the three models (internal parameter vectors)
llv = list(br = function(q){ G = Gam.of(q); ll(G, rep(0, D)) },
           limit = function(q){ G = Gam.of(q); f = c(basis %*% q[ib]); ll(scale.vario(G, f), rep(0, D)) },
           sbr = function(q){ G = Gam.of(q); xi = lev(q) + c(basis %*% q[ib]); ll(scale.vario(G, xi), xi) })
idx.of = list(br = iv, limit = c(iv, ib), sbr = if(fixed) c(iv, ib) else 1:ic)
obj.of = function(model) function(q){ j = idx.of[[model]]; if(any(q < lb[j] | q > ub[j])) return(Inf); v = llv[[model]](q); if(all(is.finite(v))) -mean(v) else Inf }
out.file = file.path(A$out.dir, paste0(name, ".rds")); ckpt = function(m) file.path(A$out.dir, sprintf("%s_search_%s.rds", name, m))
res = if(file.exists(out.file)) readRDS(out.file) else list(name = name, n = n, ncl = length(unique(cl)), D = D, K = K, miss = if(is.null(W)) 0 else 1 - mean(W),
    lik = A$lik, blocks = if(block) list(tile.km = A$tile.km, u = A$u.block, overlap = A$overlap, sites = Bs, n.years = nrow(d$Z), row = cl), pairs = if(pair) list(km = A$pair.km, n = nrow(P)),
    loc.unit = d$loc.unit, k = k, basis = A$basis, anchor = A$anchor, anchor.site = s.c, L.xi = A$L.xi, level = A$level, opts = A[c("ndir", "maxit", "n.polish", "seed")])
basis.of = function(r) if(is.null(r$basis)) "tprs" else r$basis                                     
if(basis.of(res) != A$basis) stop(out.file, " holds a fit with the ", basis.of(res), " basis; use another out.dir")
if(!identical(if(is.null(res$anchor)) "none" else res$anchor, A$anchor)) stop(out.file, " holds a fit with another anchor; use another out.dir")
save.res = function() saveRDS(res, out.file)
logf("==== %s: n = %d events (%d clusters, %.1f%% missing), D = %d, %s basis k = %d (%d coefficients), level %s%s; likelihood on %d core(s), directions on %d, gradient on %d ====",
     name, n, length(unique(cl)), 100*res$miss, D, A$basis, k, K, A$level, if(is.na(s.c)) "" else sprintf(" at site %d (centre)", s.c), lik.cores, dir.cores, gr.cores)
t1 = proc.time()[3]; v1 = obj.of("sbr")(c(br.starts[[1]], rep(0.1, K), if(!fixed) 0)); logf("one likelihood evaluation: %.2f s (value %.4f)", proc.time()[3] - t1, v1)

### fits ###
## objective with the Brown-Resnick approximation of the sBR model (code/R/model.R)
sur.obj = function(q){ j = idx.of$sbr; if(any(q < lb[j] | q > ub[j])) return(Inf); M = br.surrogate(list(Gam = Gam.of(q), xi = lev(q) + c(basis %*% q[ib])))
    v = ll(scale.vario(M$Gam, M$xi), M$xi); if(all(is.finite(v))) -mean(v) else Inf }
sur.search = function(model, init, j){ S = lapply(A$seed + seq_len(A$nseed) - 1, function(sd) search.surrogate(obj.of(model), sur.obj, init, iv, setdiff(j, iv), lb[j], ub[j],
        b.sd = A$b.sd, maxit = A$maxit, seed = sd, n.obs = n, n.polish = A$n.polish, label = paste(name, model, if(A$nseed > 1) sprintf("seed %d", sd) else ""), logf = logf, ncores = gr.cores))
    v = sapply(S, `[[`, "value"); if(A$nseed > 1) logf("[%s %s] log-lik from %d seeds: %s", name, model, A$nseed, paste(sprintf("%.2f", -n*v), collapse = " "))
    st = S[[which.min(v)]]; st$seed.values = v; st }
fit.model = function(model, init, dir.scale = NULL){ t0 = proc.time()[3]; j = idx.of[[model]]
    st = if(A$opt == "surrogate" && model == "sbr") sur.search(model, init, j) else
          if(A$opt == "surrogate" && model == "limit") search.bfgs(obj.of(model), init, iv, setdiff(j, iv), lb[j], ub[j], nstart = 2, b.sd = A$b.sd, maxit = A$maxit,
                                                                   seed = A$seed, n.obs = n, n.polish = A$n.polish, label = paste(name, model), logf = logf, ncores = gr.cores) else search3(obj.of(model), init, iv = iv, is = setdiff(j, iv), ndir = if(model == "br") 0 else A$ndir, dir.scale = dir.scale, maxit = A$maxit,
                 seed = A$seed, dir.cores = dir.cores, n.obs = n, n.polish = A$n.polish, ckpt = ckpt(model), time.up = timer$up, label = paste(name, model), logf = logf)
    q = canon(st$par); if(!is.finite(obj.of(model)(q))) q = st$par; list(q = q, par = to.out(q, model), value = obj.of(model)(q), evals = st$evals, hours = (proc.time()[3] - t0)/3600, search = st[c("step1", "step3", "polish")], mirror = if(!is.null(st$sur)) st[c("sur", "values", "gap", "seed.values")]) }
## copy the BR fit (and, for the same rank and basis, the limit and free-level fits) from ref.dir when it is given
rf = c(file.path(A$ref.dir, paste0(name, ".rds")), Sys.glob(file.path(A$ref.dir, sprintf("%s_k*.rds", base)))); rf = rf[file.exists(rf) & grepl(sprintf("^%s_k[0-9]+\\.rds$", base), basename(rf))]
if(fixed && nzchar(A$ref.dir) && length(rf)){ rf = rf[1]; r0 = readRDS(rf); same = basename(rf) == paste0(name, ".rds") && basis.of(r0) == A$basis
    got = c(Filter(function(m) m %in% A$stage && is.null(res[[m]]) && !is.null(r0[[m]]) && (m == "br" || same), c("br", "limit")),
            if(same && is.null(res$free.sbr) && !is.null(r0$sbr) && identical(if(is.null(r0$level)) "free" else r0$level, "free")) "sbr")
    for(m in got) res[[if(m == "sbr") "free.sbr" else m]] = r0[[m]]
    if(length(got)){ res$br.ref = br.ref; save.res(); logf("[level %s] copied %s from %s", A$level, paste(got, collapse = ", "), rf) } }
if("br" %in% A$stage && is.null(res$br)){ other = Filter(function(r) !is.null(r$br), fits.k())
    if(length(other)){ res$br = other[[1]]$br; res$br.ref = br.ref; save.res(); logf("[BR] copied from %s: mean nll %.6f", other[[1]]$name, res$br$value) } }
if("br" %in% A$stage && is.null(res$br)){
    fits = lapply(seq_along(br.starts), function(i){ unlink(ckpt("br")); f = fit.model("br", br.starts[[i]]); f })
    res$br = fits[[which.min(sapply(fits, `[[`, "value"))]]; res$br$start.values = sapply(fits, `[[`, "value"); res$br.ref = br.ref; save.res()
    logf("[BR] mean nll %.6f (starts %s; reference value %s): %s", res$br$value, paste(sprintf("%.6f", res$br$start.values), collapse = " "), format(br.ref, digits = 9), fmt.par(res$br$par[iv])) }
dscale = function(q) c(rep(max(1, sqrt(sum(q[ib]^2))), K), if(!fixed) 1)
if("sbr" %in% A$stage && is.null(res$sbr) && !is.null(res$br)){
    res$sbr = fit.model("sbr", c(res$br$q, rep(0, K), if(!fixed) 0), dscale); res$sbr$at.bound = !fixed && abs(res$sbr$q[ic]) > asinh(A$L.xi) - 1e-3; save.res()
    logf("[sBR] mean nll %.6f (BR %.6f, log-lik gain %.2f)%s: %s", res$sbr$value, res$br$value, n*(res$br$value - res$sbr$value),
         if(res$sbr$at.bound) " AT THE LEVEL BOUND" else "", fmt.par(res$sbr$par))
    if(fixed && !is.null(res$free.sbr)) logf("[sBR, xibar = %g] LR statistic against the free level: %.3f (free xibar %.3f)", lev0, 2*n*(res$sbr$value - res$free.sbr$value), res$free.sbr$par[["xibar"]]) }
if("limit" %in% A$stage && is.null(res$limit) && !is.null(res$br)){
    res$limit = fit.model("limit", c(res$br$q, rep(0, K)), function(q) rep(max(1, sqrt(sum(q[ib]^2))), K)); save.res()
    logf("[limit xibar -> +Inf] mean nll %.6f: %s", res$limit$value, fmt.par(res$limit$par[1:(4+K)])) }
if(!is.null(res$sbr) && !is.null(res$limit) && is.null(res$aic)){
    res$aic = c(BR = 2*n*res$br$value + 2*4, limit = 2*n*res$limit$value + 2*(4 + K), sBR = 2*n*res$sbr$value + 2*(4 + K + !fixed))
    if(fixed && !is.null(res$free.sbr)) res$lr.zero = 2*n*(res$sbr$value - res$free.sbr$value); save.res()
    logf("AIC: %s", paste(sprintf("%s %.1f", names(res$aic), res$aic), collapse = ", ")) }

### profile over the level ###
if("profile" %in% A$stage && !is.null(res$sbr) && !fixed){
    pfile = function(key) file.path(A$out.dir, sprintf("%s_profile_%s.rds", name, key))          # one file per chain: list(<key> = points)
    c.hat = sinh(res$sbr$q[ic]); g = sort(unique(c(A$grid[abs(A$grid) <= A$L.xi])))
    chains = list(up = g[g > c.hat], down = rev(g[g < c.hat])); chains = if(A$dir == "both") chains else chains[A$dir]
    ## a forked chain stops at the time limit; the main process then exits
    run.chain = function(cg, key, fork = FALSE){ cur = res$sbr$q[-ic]; out = if(file.exists(pfile(key))) readRDS(pfile(key))[[key]] else list()
        for(cc in cg){ lab = sprintf("%g", cc); if(!is.null(out[[lab]])){ cur = out[[lab]]$q; next }
            if(fork){ if(timer$hours() > A$max.hours) break } else timer$up(sprintf("profile %s %s", key, lab)); fo = function(q) obj.of("sbr")(c(q, asinh(cc))); t0 = proc.time()[3]; best = list(par = cur, value = fo(cur))
            for(r in 1:3){ z = nm.run(fo, best$par, A$maxit); gain = n*(best$value - z$value); if(z$value < best$value) best = z[c("par", "value")]; if(!is.finite(gain) || gain < 1e-3) break }
            out[[lab]] = list(xibar = cc, q = best$par, value = best$value, sec = proc.time()[3] - t0); cur = best$par
            saveRDS(setNames(list(out), key), pfile(key)); logf("[profile %s] xibar %g: mean nll %.6f (%.1f min)", key, cc, best$value, (proc.time()[3] - t0)/60) }
        out }
    P = if(lik.cores == 1 && length(chains) > 1) mc.check(parallel::mclapply(names(chains), function(k) run.chain(chains[[k]], k, TRUE), mc.cores = 2)) else
        lapply(names(chains), function(k) run.chain(chains[[k]], k)); names(P) = names(chains)
    if(any(lengths(P) < lengths(chains))) timer$up("profile")                                  # a forked chain stopped at the time limit
    logf("profile (%s): %s", A$dir, paste(unlist(lapply(P, function(ch) if(length(ch)) sprintf("%g: %.3f", sapply(ch, `[[`, "xibar"), -n*sapply(ch, `[[`, "value")))), collapse = ", "))
}

### standard errors ###
## scores S of the events and Hessian H of the log-likelihood; sandwich (scores summed over clusters) and Hessian standard errors
jac = function(model, q, free){ f = function(t){ z = q; z[free] = t; llv[[model]](z) }; se = rep(NA, length(q))
    S = numDeriv::jacobian(f, q[free], method = "simple"); H = numDeriv::hessian(function(t) sum(f(t)), q[free], method.args = list(r = 4))
    if(!all(is.finite(S)) || !all(is.finite(H))){ logf("[SE, %s] non-finite derivatives (a step left the parameter space): SEs set to NA", model); return(list(se = se, se.h = se, eig = c(NA, NA))) }
    eig = eigen(H, symmetric = TRUE, only.values = TRUE)$values; se.h = se
    if(max(eig) < 0){ Hi = solve(H); se[free] = sqrt(pmax(diag(Hi %*% crossprod(rowsum(S, cl)) %*% Hi), 0)); se.h[free] = sqrt(diag(-Hi)) }
    list(se = se, se.h = se.h, eig = range(eig), S = S, H = H) }
if("se" %in% A$stage && !is.null(res$sbr) && is.null(res$se)){ timer$up("standard errors"); t0 = proc.time()[3]
    mods = c("br", if(!is.null(res$limit)) "limit", "sbr")                                           # the limit is optional
    to.se = function(se, q, model){ o = rep(NA, ic); o[seq_along(se)] = se; o[1] = o[1]*d$loc.unit; if(model == "sbr") o[ic] = se[ic]*cosh(q[ic]); setNames(o, par.names) }
    if(A$app == "florida"){
        free.s = if(res$sbr$at.bound) 1:(ic-1) else idx.of$sbr
        S = sapply(mods, function(m) jac(m, res[[m]]$q, if(m == "sbr") free.s else idx.of[[m]]), simplify = FALSE)
        res$se = c(list(type = "sandwich (storm clusters)"), sapply(mods, function(m) to.se(S[[m]]$se, res[[m]]$q, m), simplify = FALSE),
                   list(eig = lapply(S, `[[`, "eig"), hessian = sapply(mods, function(m) to.se(S[[m]]$se.h, res[[m]]$q, m), simplify = FALSE)))
        for(m in names(S)){ rt = S[[m]]$se/S[[m]]$se.h; bad = which(rt < 0.1 | rt > 10)
            if(length(bad)) logf("[SE, %s] WARNING: sandwich/Hessian SE ratio outside (0.1, 10) for %s (sBR near BR?)", m, paste(par.names[bad], collapse = ", ")) }
    } else {
        ## delete-one jackknife over the events (spectral) or the years (block, pairwise)
        n.jk = if(block) nrow(d$Z) else n
        jk = parallel::mclapply(seq_len(n.jk), function(j){ if(block && !j %in% cl) return(sapply(mods, function(m) list(res[[m]]$q)))   # a year without block-events
            llj = if(block) make.ll.block(block.data(d$Z[-j,,drop=FALSE], Bs, A$u.block)) else if(pair) make.ll.pair(d$Z[-j,,drop=FALSE], P) else make.ll(X[-j,,drop=FALSE], NULL, 1)
            loo = function(model) function(q){ jj = idx.of[[model]]; if(any(q < lb[jj] | q > ub[jj])) return(Inf)
                G = Gam.of(q); xi = if(model == "sbr") lev(q) + c(basis %*% q[ib]) else rep(0, D)
                Gs = if(model == "limit") scale.vario(G, c(basis %*% q[ib])) else scale.vario(G, xi); v = llj(Gs, xi); if(all(is.finite(v))) -mean(v) else Inf }
            sapply(mods, function(m){ cur = list(par = res[[m]]$q, value = loo(m)(res[[m]]$q))
                for(r in 1:A$n.polish){ z = nm.run(loo(m), cur$par, A$maxit); gain = (n - 1)*(cur$value - z$value); if(z$value < cur$value) cur = z; if(!is.finite(gain) || gain < 1e-3) break }
                list(canon(cur$par)) }) }, mc.cores = min(A$ncores, n.jk), mc.preschedule = FALSE); mc.check(jk)
        jse = function(m){ Q = t(sapply(jk, function(z) { q = z[[m]]; to.out(q, m) })); keep = colSums(is.na(Q)) == 0
            o = rep(NA, ic); o[keep] = sqrt((n.jk - 1)/n.jk*colSums(sweep(Q[,keep,drop=FALSE], 2, colMeans(Q[,keep,drop=FALSE]))^2)); setNames(o, par.names) }
        res$se = c(list(type = if(block || pair) "delete-one-year jackknife" else "delete-one jackknife"), sapply(mods, jse, simplify = FALSE), list(jk = jk))
    }
    res$se$hours = (proc.time()[3] - t0)/3600; save.res()
    for(m in mods) logf("[SE, %s] %s: %s", res$se$type, m, fmt.par(res$se[[m]][!is.na(res$se[[m]])])) }

### model comparison ###
## clic  -2 loglik + 2 tr(J H^{-1}) (Varin and Vidoni, 2005), with scores summed over storms
## loo   sum_j log-likelihood of unit j at the delete-one estimate; larger is better
if("clic" %in% A$stage && A$app == "florida" && !is.null(res$sbr) && !is.null(res$limit) && is.null(res$clic)){ timer$up("CLIC"); t0 = proc.time()[3]
    one = function(m){ g = jac(m, res[[m]]$q, idx.of[[m]]); ll = -n*res[[m]]$value
        if(is.null(g$H) || !is.finite(g$eig[2]) || g$eig[2] >= 0) return(list(loglik = ll, pen = NA, clic = NA, npar = length(idx.of[[m]]), eig = g$eig))
        J = crossprod(rowsum(g$S, cl)); pen = sum(diag(solve(-g$H, J)))
        list(loglik = ll, pen = pen, clic = -2*ll + 2*pen, npar = length(idx.of[[m]]), eig = g$eig, H = g$H, J = J, se = g$se) }
    res$clic = lapply(c(br = "br", limit = "limit", sbr = "sbr"), one); res$clic$hours = (proc.time()[3] - t0)/3600; save.res()
    logf("[CLIC] %s", paste(sprintf("%s: loglik %.1f, tr(J H^-1) %.1f (%d parameters), CLIC %.1f", c("br", "limit", "sbr"),
         sapply(res$clic[1:3], `[[`, "loglik"), sapply(res$clic[1:3], `[[`, "pen"), sapply(res$clic[1:3], `[[`, "npar"), sapply(res$clic[1:3], `[[`, "clic")), collapse = "; ")) }
if("loo" %in% A$stage && A$app == "redsea" && !is.null(res$se$jk) && is.null(res$loo)){
    ## unit j: event j (spectral) or year j (block, pairwise)
    mods = setNames(nm = c("br", if(!is.null(res$limit)) "limit", "sbr"))
    res$loo = sapply(mods, function(m) sum(sapply(seq_along(res$se$jk), function(j) sum(llv[[m]](res$se$jk[[j]][[m]])[cl == j])))); save.res()
    logf("[LOO] log score: %s (in-sample log-lik: %s)", paste(sprintf("%s %.2f", names(res$loo), res$loo), collapse = ", "),
         paste(sprintf("%s %.2f", mods, -n*sapply(mods, function(m) res[[m]]$value)), collapse = ", ")) }

### extremal coefficients ###
if("theta" %in% A$stage && !is.null(res$sbr) && !is.null(res$limit) && is.null(res$theta)){ timer$up("extremal coefficients"); t0 = proc.time()[3]
    Gb = Gam.of(res$br$q); Gl = scale.vario(Gam.of(res$limit$q), c(basis %*% res$limit$q[ib])); Gs = Gam.of(res$sbr$q); xs = lev(res$sbr$q) + c(basis %*% res$sbr$q[ib])
    th = function(i, j) if(i == j) 1 else theta.pair(Gs[i,j], xs[i], xs[j])
    maps = lapply(seq_along(d$ref.sites), function(r){ j = d$ref.sites[r]
        cbind(emp = d$emp.ref[,r], BR = 2*pnorm(sqrt(Gb[,j]/2)), limit = 2*pnorm(sqrt(Gl[,j]/2)), sBR = unlist(parallel::mclapply(1:D, function(i) th(i, j), mc.cores = A$ncores))) })
    pr = d$pairs; pt = cbind(emp = d$emp.pairs, BR = 2*pnorm(sqrt(Gb[pr]/2)), limit = 2*pnorm(sqrt(Gl[pr]/2)),
                             sBR = unlist(parallel::mclapply(seq_len(nrow(pr)), function(k) th(pr[k,1], pr[k,2]), mc.cores = A$ncores)))
    mae = sapply(c("BR", "limit", "sBR"), function(m) mean(abs(pt[,m] - pt[,"emp"]), na.rm = TRUE))
    res$theta = list(ref.sites = d$ref.sites, maps = maps, pairs.theta = pt, mae = mae, hours = (proc.time()[3] - t0)/3600); save.res()
    logf("[extremal coefficients] mean |fitted - empirical| over 2000 pairs: %s", paste(sprintf("%s %.4f", names(mae), mae), collapse = ", ")) }
logf("done (%.2f h)", timer$hours())
