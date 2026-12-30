## Trial: Florida and Red Sea applications with xi(s) = c - (Gamma eta)(s)/sqrt(1 - eta' Gamma eta), eta = B b, and a free mean loading c.
## Penalised likelihood (Cauchy penalties of scale pen.scale on b), three-step Nelder-Mead search.
## Florida: sandwich standard errors over storms; Red Sea: delete-one jackknife.
##   Rscript code/legacy/revision_trials/revision_application_anchorfree.R app="'florida'" p.vals=1 ncores=48
rm(list = ls())
app = "florida"; p.vals = c(1, 10, Inf); redsea.events = "u10"
pen.scale = 2.5; ndir = 12; maxit = 1000; n.polish = 10; c.lim = 60; c.flat = -10
stage = c("fit", "se", "theta"); tag = "gadi"; out.dir = "data"; seed = 20261206; max.hours = Inf
ncores = as.integer(Sys.getenv("PBS_NCPUS", unset = max(1, parallel::detectCores() - 1)))
for (arg in commandArgs(TRUE)) eval(parse(text = arg))
suppressMessages({library(parallel); library(numDeriv)})
logf <- function(...) {cat(sprintf(...), "\n"); flush.console()}
T0 = proc.time()[3]; hours <- function() (proc.time()[3] - T0)/3600
time.up <- function(where){ if(hours() > max.hours){
    logf("max.hours = %g reached before %s: state saved; repeat the command to resume", max.hours, where); quit(save = "no", status = 3) } }
logf("revision_application_anchorfree: app %s, pen.scale %g, ndir %d, maxit %d, ncores %d, stages %s, tag %s (%s)", app, pen.scale, ndir,
     maxit, ncores, paste(stage, collapse = ","), tag, format(Sys.time()))

### data ###
lp.norm <- function(Z, p){ m = apply(Z, 1, max); r =if(is.infinite(p)) m else m*rowSums((Z/m)^p)^(1/p); r[!is.finite(r)] = 0; r }
if(app == "florida"){
    load("data/legacy/florida_agg/hourly_b3.RData")                                      # Y (hourly totals, 3x3 blocks), coord.utm
    pwm.gpd <- function(y){ y <- sort(y); n <- length(y); p <- (seq_len(n)-0.35)/n; a0 <- mean(y); a1 <- mean((1-p)*y)
        c(2-a0/(a0-2*a1), 2*a0*a1/(a0-2*a1)) }
    to.pareto <- function(y){ n <- length(y); Fe <- rank(y, ties.method = "average")/(n+1); thr <- quantile(y[y>0], 0.95, names = FALSE); ex <- y > thr
        if(sum(ex) >= 30){ pr <- pwm.gpd(y[ex]-thr); z <- pmax(1+pr[1]*(y[ex]-thr)/pr[2], 1e-300); Fe[ex] <- 1-pmax(mean(ex)*z^(-1/pr[1]), 0.1/(n+1)) }
        1/(1-Fe) }
    wet <- Y > 0; Z <- apply(Y, 2, to.pareto); Z[!wet] <- 0; rm(Y); invisible(gc())
    D <- ncol(Z); loc.unit = 60; loc <- apply(coord.utm/60000, 2, function(x) x - median(x)); loc.plot = loc*loc.unit   # km, median-centred
    bc <- as.matrix(expand.grid(quantile(loc[,1], c(0.2,0.8)), quantile(loc[,2], c(0.2,0.8)))); centres.plot = bc*loc.unit
    basis <- sapply(1:nrow(bc), function(i){ y = dnorm(sqrt((loc[,1]-bc[i,1])^2 + (loc[,2]-bc[i,2])^2), 0, ncol(loc)*2); y = y - mean(y); y/sqrt(sum(y^2)) })
    r0 <- rowSums(Z)/D
    settings <- lapply(p.vals, function(p){ rp = lp.norm(Z, p)/(if(is.infinite(p)) 1 else D^(1/p)); u = quantile(rp, 0.95, names = FALSE, type = 1)
        idx = which(r0 > u); list(name = sprintf("florida_p%s", p), label = sprintf("Florida, p = %s", p), p = p, u = u, idx = idx,
            X = Z[idx,,drop=FALSE]/u, W = wet[idx,,drop=FALSE], cl = cumsum(c(1, diff(idx) > 24)), paper.key = sprintf("p=%s,q=0.95", p)) })
    ref.sites <- sapply(list(c(0.25,0.25), c(0.25,0.75)), function(pr){ target = c(quantile(loc[,1], pr[1]), quantile(loc[,2], pr[2]))
        which.min(colSums((t(loc) - target)^2)) })                                # reference blocks of the paper's Figure 6
    emp.theta <- function(i, j, u = 100) 2 - 2*sum(Z[,i] > u & Z[,j] > u)/(sum(Z[,i] > u) + sum(Z[,j] > u))
    br.starts = list(c(0.2,1,0,1), c(0.19,1.2,0.4,0.94), c(0.22,1.2,-0.4,1.06))
} else if(app == "redsea"){
    load("data/raw/data_application.RData")                                           # distmat, loc.sub, loc.sub.trans (km), maxima.frechet, empirical.extcoef.mat
    D = ncol(maxima.frechet); loc.unit = 100; loc = loc.sub.trans/loc.unit; loc.plot = loc.sub
    basis.sites = unlist(lapply(quantile(loc.sub.trans[,1], seq(0.1,0.9,length.out=5)), function(x){ idx = abs(loc.sub.trans[,1] - x) < 5
        which(idx)[which.min(abs(loc.sub.trans[idx,2] - median(loc.sub.trans[idx,2])))] }))      # kernel centres of code/legacy/application.R
    basis = sapply(basis.sites, function(x){ y = dnorm(distmat[x,], 0, ncol(distmat)*2); y = y - mean(y); y/sqrt(sum(y^2)) }); centres.plot = loc.plot[basis.sites,]
    u = 10; idx = if(redsea.events == "u10") which(rowMeans(maxima.frechet) > u) else sort(order(-rowSums(maxima.frechet))[1:3])
    settings = list(list(name = sprintf("redsea_%s", redsea.events), label = sprintf("Red Sea, %d events", length(idx)), u = u, idx = idx,
        X = maxima.frechet[idx,,drop=FALSE]/u, W = NULL, cl = seq_along(idx), paper.key = NULL))
    ref.sites = basis.sites[c(2,4)]                                               # south and north kernel centres
    if(file.exists("data/legacy/extcoef_application_RedSea_MaxStable.RData")){                # empirical coefficients of the first version (code/legacy/plots.R)
        suppressMessages(library(Matrix)); load("data/legacy/extcoef_application_RedSea_MaxStable.RData"); EC = as.matrix(empirical.extcoef.mat)
        emp.theta <- function(i, j) EC[i,j]
    } else { Fr = apply(maxima.frechet, 2, function(x) rank(x)/(length(x) + 1))   # otherwise the F-madogram estimator
        emp.theta <- function(i, j){ nu = mean(abs(Fr[,i] - Fr[,j]))/2; (1 + 2*nu)/(1 - 2*nu) } }
    br.starts = list(c(0.65,1.16,0.7,1.14), c(0.6,1.2,0,1), c(0.6,1.2,-0.5,0.9))
} else stop("app must be 'florida' or 'redsea'")
stopifnot(max(abs(colSums(basis))) < 1e-10)
K = ncol(basis); iv = 1:4; ib = 4 + 1:K; ic = 5 + K; npar = 5 + K; is = c(ib, ic)
par.names = c("lambda", "vartheta", "zeta", "m", paste0("b", 1:K), "c")
lb = c(0.01, 0.01, -pi/2, 0.01, rep(-Inf, K), -c.lim); ub = c(Inf, 1.99, pi/2, 100, rep(Inf, K), c.lim)

### model ###
Vmat <- function(p) matrix(c(cos(p[3]), p[4]*sin(p[3]), -sin(p[3]), p[4]*cos(p[3])), 2, 2)
Gam.fun <- function(p) (as.matrix(dist(loc %*% t(Vmat(p))))/p[1])^p[2]
xi.F <- function(par, G){ eta = c(basis %*% par[ib]); Ge = c(G %*% eta); s2 = 1 - sum(eta*Ge); if(!is.finite(s2) || s2 <= 0) return(NULL); par[ic] - Ge/sqrt(s2) }
canon <- function(par){ if(abs(par[3]) > pi/4) par[c(1,3,4)] = c(par[1]/par[4], par[3] - sign(par[3])*pi/2, 1/par[4]); par }   # same gamma
pen <- function(par) if(is.finite(pen.scale) && length(par) == npar) sum(log1p((par[ib]/pen.scale)^2)) else 0   # 0 for BR (4 parameters)
## log intensity, complete observations (conditioning on site 1)
ll.all <- function(G, xi, X){
    m = nrow(X); o = 2:ncol(X); gi = G[o,1]; R = tryCatch(chol(outer(gi,gi,"+") - G[o,o]), error = function(e) NULL); if(is.null(R)) return(rep(-Inf,m))
    lf = pnorm(xi, log.p = TRUE); Zc = log(X[,o,drop=FALSE]) - log(X[,1]) + rep(gi + lf[o] - lf[1], each = m); W = backsolve(R, t(Zc), transpose = TRUE)
    v = backsolve(R, xi[o] - xi[1], transpose = TRUE); k = 1 - sum(v^2); if(!is.finite(k) || k <= 0) return(rep(-Inf,m))
    al = backsolve(R, v)/sqrt(k)
    -0.5*colSums(W^2) - sum(log(diag(R))) - length(o)/2*log(2*pi) + pnorm(c(Zc %*% al) + xi[1]/sqrt(k), log.p = TRUE) - lf[1] - rowSums(log(X)) - log(X[,1])
}
## log intensity of the events in Xg (values at the wet sites U, shared), conditioning on the first wet site; checked against
## fit.model(partial = TRUE) in code/legacy/revision_trials/revision_florida_anchor.R (same formula, one event at a time)
ll.U <- function(U, Xg, G, xi, lf){
    m = nrow(Xg); if(length(U) == 1) return(-2*log(Xg[,1]))
    i = U[1]; o = U[-1]; gi = G[o,i]; R = tryCatch(chol(outer(gi,gi,"+") - G[o,o,drop=FALSE]), error = function(e) NULL); if(is.null(R)) return(rep(-Inf,m))
    Zc = log(Xg[,-1,drop=FALSE]) - log(Xg[,1]) + rep(gi + lf[o] - lf[i], each = m); W = backsolve(R, t(Zc), transpose = TRUE)
    v = backsolve(R, xi[o] - xi[i], transpose = TRUE); k = 1 - sum(v^2); if(!is.finite(k) || k <= 0) return(rep(-Inf,m))
    al = backsolve(R, v)/sqrt(k)
    -0.5*colSums(W^2) - sum(log(diag(R))) - length(o)/2*log(2*pi) + pnorm(c(Zc %*% al) + xi[i]/sqrt(k), log.p = TRUE) - lf[i] - rowSums(log(Xg)) - log(Xg[,1])
}
## per-event log intensities as a function of (G, xi); events with the same wet set share one factorisation; nc > 1 splits the
## wet sets over nc forked workers
make.ll <- function(X, W, nc){
    if(is.null(W)) return(function(G, xi) ll.all(G, xi, X))
    key = apply(W, 1, function(w) paste(which(w), collapse = ",")); grp = unname(split(seq_len(nrow(X)), key))
    grp = grp[order(-sapply(grp, function(g) sum(W[g[1],])))]; Us = lapply(grp, function(g) which(W[g[1],]))
    Xs = lapply(seq_along(grp), function(k) X[grp[[k]], Us[[k]], drop = FALSE])
    run = function(ks, G, xi, lf) lapply(ks, function(k) ll.U(Us[[k]], Xs[[k]], G, xi, lf))
    chunks = split(seq_along(grp), rep(seq_len(nc), length.out = length(grp))); ord = if(nc == 1) seq_along(grp) else unlist(chunks)
    function(G, xi){ lf = pnorm(xi, log.p = TRUE)
        v = if(nc == 1) run(seq_along(grp), G, xi, lf) else { r = mclapply(chunks, run, G = G, xi = xi, lf = lf, mc.cores = nc)
            if(any(sapply(r, inherits, "try-error"))) stop(r[sapply(r, inherits, "try-error")][[1]]); unlist(r, recursive = FALSE) }
        out = numeric(nrow(X)); for(j in seq_along(ord)) out[grp[[ord[j]]]] = v[[j]]; out }
}
## bivariate extremal coefficient, stable on the log scale for any level (code/legacy/revision_trials/revision_florida_theta.R)
cond.term <- function(g, xk, xo){ lk = pnorm(xk, log.p = TRUE); lo = pnorm(xo, log.p = TRUE); dd = xk - xo; s = sqrt(2*g - dd^2)
    integrate(function(p) pnorm((lo - lk + g - dd*qnorm(log(p) + lk, log.p = TRUE))/s), 0, 1, rel.tol = 1e-8, subdivisions = 500L)$value }
theta.sbr <- function(G, xi, i, j) if(i == j) 1 else cond.term(G[i,j], xi[i], xi[j]) + cond.term(G[i,j], xi[j], xi[i])

### optimisers ###
nm.run <- function(fn, par, maxit){ r = optim(par, fn, method = "Nelder-Mead", control = list(maxit = maxit))
    list(par = r$par, value = r$value, evals = unname(r$counts[1]), conv = r$convergence) }
## L-BFGS-B on the centred total objective (the relative stopping rule on a mean of order 1e2-1e3 otherwise stops early), twice
lbfgs.c <- function(fn, init, lo, up, n){ f0 = fn(init); if(!is.finite(f0)) f0 = 0; g = function(p){ v = n*(fn(p) - f0); if(is.finite(v)) v else 1e10 }
    run = function(p) tryCatch(optim(p, g, method = "L-BFGS-B", lower = lo, upper = up, control = list(maxit = 1000)), error = function(e) list(par = p, value = g(p), convergence = 99))
    r1 = run(init); r2 = run(r1$par); r = if(r2$value <= r1$value) r2 else r1; list(par = r$par, value = fn(r$par), conv = r$convergence) }
## the 3-step search of the paper's fit.model (code/legacy/revision_trials/revision_sim_anchorfree.R, fit.model.archived), then joint polishing restarts.
## obj(par): penalised mean negative log-likelihood, Inf outside the parameter space. Checkpointed after every optimisation.
search3 <- function(obj, init, iv, is, ndir, maxit, seed, dir.cores, n.obs, n.polish, ckpt.file, label = ""){
    st = if(!is.null(ckpt.file) && file.exists(ckpt.file)) local({load(ckpt.file); st}) else list()
    keep = function() if(!is.null(ckpt.file)) save(st, file = ckpt.file)
    sub.fn = function(block, base) function(q){ p = base; p[block] = q; obj(p) }
    if(is.null(st$step1)){ time.up(paste(label, "step 1")); t0 = proc.time()[3]; st$step1 = nm.run(obj, init, maxit); st$step1$min = (proc.time()[3]-t0)/60; keep()
        logf("[%s] step 1: obj %.6f, %d evals, %.1f min", label, st$step1$value, st$step1$evals, st$step1$min) }
    if(is.null(st$dirs)){ set.seed(seed); a = matrix(rnorm(ndir*length(is)), ncol = length(is)); st$dirs = a/sqrt(rowSums(a^2)); st$step2 = vector("list", ndir); keep() }
    base2 = st$step1$par
    one.dir = function(k){ t0 = proc.time()[3]; r = nm.run(sub.fn(is, base2), st$dirs[k,], maxit); p = base2; p[is] = r$par; r$par = p; r$min = (proc.time()[3]-t0)/60; r }
    todo = which(sapply(st$step2, is.null))
    if(length(todo) && dir.cores > 1){ time.up(paste(label, "step 2")); r = mclapply(todo, one.dir, mc.cores = dir.cores, mc.preschedule = FALSE)
        bad = sapply(r, inherits, "try-error"); if(any(bad)) stop(r[bad][[1]]); st$step2[todo] = r; keep() }
    for(k in todo[dir.cores <= 1]){ time.up(sprintf("%s step 2, direction %d", label, k)); st$step2[[k]] = one.dir(k); keep()
        logf("[%s] step 2, direction %d/%d: obj %.6f, %d evals, %.1f min", label, k, ndir, st$step2[[k]]$value, st$step2[[k]]$evals, st$step2[[k]]$min) }
    v2 = sapply(st$step2, `[[`, "value")
    if(is.null(st$step3)){ time.up(paste(label, "step 3")); best2 = st$step2[[which.min(v2)]]; t0 = proc.time()[3]
        r = nm.run(sub.fn(iv, best2$par), best2$par[iv], maxit); p = best2$par; p[iv] = r$par; r$par = p; r$min = (proc.time()[3]-t0)/60; st$step3 = r; keep()
        logf("[%s] step 2: best obj %.6f (directions: %s); step 3: obj %.6f, %d evals, %.1f min", label, min(v2), paste(sprintf("%.3f", v2), collapse = " "), r$value, r$evals, r$min) }
    if(is.null(st$polish)){ st$polish = list(); st$polish.done = FALSE }
    cur = if(length(st$polish)) st$polish[[length(st$polish)]] else if(st$step1$value < st$step3$value) st$step1 else st$step3
    while(!st$polish.done && length(st$polish) < n.polish){ time.up(sprintf("%s polish %d", label, length(st$polish) + 1)); t0 = proc.time()[3]
        r = nm.run(obj, cur$par, maxit); r$min = (proc.time()[3]-t0)/60; gain = n.obs*(cur$value - r$value); if(r$value > cur$value) r[c("par","value")] = cur[c("par","value")]
        st$polish[[length(st$polish) + 1]] = r; st$polish.done = gain < 1e-3; cur = r; keep()
        logf("[%s] polish %d: obj %.6f (log-lik gain %.4f), %d evals, %.1f min", label, length(st$polish), r$value, gain, r$evals, r$min) }
    st$par = cur$par; st$value = cur$value; keep(); st
}
## sandwich information (scores summed within clusters cl) and Hessian of the penalised log-likelihood, for the parameters in free
sandwich <- function(ll.vec, par, free, cl){
    f = function(t){ p = par; p[free] = t; p }
    S = numDeriv::jacobian(function(t) ll.vec(f(t)), par[free], method = "simple")
    H = numDeriv::hessian(function(t){ p = f(t); sum(ll.vec(p)) - pen(p) }, par[free], method.args = list(r = 4))
    eig = eigen(H, symmetric = TRUE, only.values = TRUE)$values; Hi = tryCatch(solve(H), error = function(e) NULL); se = rep(NA, npar); se.h = se
    if(!is.null(Hi) && max(eig) < 0){ se[free] = sqrt(pmax(diag(Hi %*% crossprod(rowsum(S, cl)) %*% Hi), 0)); se.h[free] = sqrt(diag(solve(-H))) }
    list(se = se, se.hess = se.h, eig = eig, free = free)
}
fmt <- function(p) paste(sprintf("%s %.4g", par.names[seq_along(p)], p), collapse = ", ")
to.km <- function(p){ p[1] = p[1]*loc.unit; p }

### fits, standard errors and extremal coefficients, per setting ###
for(s in settings){
    out.file = file.path(out.dir, sprintf("revision_application_anchorfree_%s_%s.RData", s$name, tag)); ckpt.file = sub("\\.RData$", "_search.RData", out.file)
    res = if(file.exists(out.file)) local({load(out.file); res}) else list(setting = s[c("name","label","u","idx","cl")], n = nrow(s$X), ncl = max(s$cl),
        miss = if(is.null(s$W)) 0 else 1 - mean(s$W), pen.scale = pen.scale, ndir = ndir, maxit = maxit, c.lim = c.lim, seed = seed, loc.unit = loc.unit, basis = basis)
    n = res$n; lik.cores = if(n >= 200) ncores else 1; dir.cores = if(lik.cores > 1) 1 else min(ncores, ndir)
    ll = make.ll(s$X, s$W, lik.cores)
    ll.vec = function(par){ G = Gam.fun(par); xi = if(length(par) == 4) rep(0, D) else xi.F(par, G); if(is.null(xi)) rep(-Inf, n) else ll(G, xi) }
    obj.br = function(p) if(any(p < lb[iv] | p > ub[iv])) Inf else { v = ll.vec(p); if(all(is.finite(v))) -mean(v) else Inf }
    obj.sbr = function(p) if(any(p < lb | p > ub)) Inf else { v = ll.vec(p); if(all(is.finite(v))) -(sum(v) - pen(p))/n else Inf }
    logf("\n==== %s: n = %d events (%d clusters, %.1f%% missing), u = %.4g; likelihood on %d core(s), directions on %d ====",
         s$label, n, res$ncl, 100*res$miss, s$u, lik.cores, dir.cores)
    t1 = proc.time()[3]; v1 = ll.vec(c(br.starts[[1]], rep(0.1, K), 0)); logf("one likelihood evaluation: %.2f s (finite: %s)", proc.time()[3] - t1, all(is.finite(v1)))
    ## comparison with the fits of the first version, if available (same data, same log-likelihood scale)
    if(is.null(res$anchored)){
        if(!is.null(s$paper.key) && file.exists("data/legacy/application_florida_5km_missing_spectral.RData")){
            e = new.env(); load("data/legacy/application_florida_5km_missing_spectral.RData", e); r = e$res.spectral[[s$paper.key]]
            if(!is.null(r)) res$anchored = list(source = "first version", br.par = r$br$par[1:4], br.value = r$br$value, sbr.par = r$sbr$par, sbr.value = r$sbr$value, k = 8) }
        if(app == "redsea" && redsea.events == "u10" && file.exists("data/legacy/revision_redsea_freelevel.RData")){
            e = new.env(); load("data/legacy/revision_redsea_freelevel.RData", e)
            res$anchored = list(source = "anchored refit, code/legacy/revision_trials/revision_redsea_freelevel.R", sbr.par = e$res$anch$par, sbr.value = e$res$anch$value, k = 4 + K) }
        if(!is.null(res$anchored)) logf("anchored sBR (%s): mean nll %.6f", res$anchored$source, res$anchored$sbr.value)
    }

    if("fit" %in% stage){
        if(is.null(res$br)){ time.up("BR fit"); t0 = proc.time()[3]
            starts = c(if(!is.null(res$anchored$br.par)) list(res$anchored$br.par), br.starts)
            if(n >= 200 && !is.null(res$anchored$br.par)) starts = starts[1:2]          # large n: the earlier BR estimate and one default start
            fits = lapply(starts, function(p0) lbfgs.c(obj.br, p0, lb[iv], ub[iv], n)); f = fits[[which.min(sapply(fits, `[[`, "value"))]]
            f$par = canon(f$par); f$value = obj.br(f$par); f$start.values = sapply(fits, `[[`, "value"); f$min = (proc.time()[3]-t0)/60
            res$br = f; save(res, file = out.file)
            logf("[BR] mean nll %.6f (starts: %s), %s; %.1f min", f$value, paste(sprintf("%.4f", f$start.values), collapse = " "), fmt(to.km(f$par)), f$min) }
        if(is.null(res$sbr)){ t0 = proc.time()[3]
            st = search3(obj.sbr, c(res$br$par, rep(0, K + 1)), iv, is, ndir, maxit, seed, dir.cores, n, n.polish, ckpt.file, s$name)
            p = canon(st$par); g = numDeriv::grad(function(t) n*obj.sbr(t), p, method = "simple")
            res$sbr = list(par = p, value = obj.sbr(p), nll = -mean(ll.vec(p)), pen = pen(p), grad = g, search = st, flat.level = p[ic] < c.flat,
                           at.bound = abs(p[ic]) > c.lim - 1e-3, min = (proc.time()[3]-t0)/60); save(res, file = out.file)
            logf("[sBR anchor-free] penalised obj %.6f, mean nll %.6f (BR %.6f; log-lik gain %.2f), penalty %.3f; %s; max|grad| %.2g%s",
                 res$sbr$value, res$sbr$nll, res$br$value, n*(res$br$value - res$sbr$nll), res$sbr$pen, fmt(to.km(p)), max(abs(g)),
                 if(res$sbr$flat.level) sprintf(" | level < %g: numerically the BR limit with gamma_C%s", c.flat, if(res$sbr$at.bound) " (at the bound)" else "") else "") }
        if(is.null(res$aic)){ res$aic = c(BR = 2*n*res$br$value + 2*4, sBR = 2*n*res$sbr$nll + 2*npar)
            if(!is.null(res$anchored)) res$aic = c(res$aic, sBR.anchored = 2*n*res$anchored$sbr.value + 2*res$anchored$k)
            save(res, file = out.file); logf("AIC: %s", paste(sprintf("%s %.1f", names(res$aic), res$aic), collapse = ", ")) }
    }

    if("se" %in% stage && !is.null(res$sbr) && is.null(res$se)){ time.up("standard errors"); t0 = proc.time()[3]
        free = setdiff(1:npar, if(res$sbr$flat.level) ic)
        if(app == "florida"){
            se.br = tryCatch(sandwich(ll.vec, res$br$par, 1:4, s$cl), error = function(e) list(se = rep(NA, npar), err = conditionMessage(e)))
            se.sbr = tryCatch(sandwich(ll.vec, res$sbr$par, free, s$cl), error = function(e) list(se = rep(NA, npar), err = conditionMessage(e)))
            res$se = list(type = "sandwich (storm clusters)", br = se.br$se[1:4], sbr = se.sbr$se, br.detail = se.br, sbr.detail = se.sbr)
        } else {
            jk = mclapply(seq_len(n), function(j){ Xj = s$X[-j,,drop=FALSE]; llj = make.ll(Xj, NULL, 1)
                lv = function(par){ G = Gam.fun(par); xi = if(length(par) == 4) rep(0, D) else xi.F(par, G); if(is.null(xi)) rep(-Inf, n - 1) else llj(G, xi) }
                ob = function(p) if(any(p < lb[iv] | p > ub[iv])) Inf else { v = lv(p); if(all(is.finite(v))) -mean(v) else Inf }
                os = function(p) if(any(p < lb | p > ub)) Inf else { v = lv(p); if(all(is.finite(v))) -(sum(v) - pen(p))/(n - 1) else Inf }
                fb = lbfgs.c(ob, res$br$par, lb[iv], ub[iv], n - 1)
                cur = list(par = res$sbr$par, value = os(res$sbr$par))
                for(k in 1:n.polish){ r = nm.run(os, cur$par, maxit); gain = (n - 1)*(cur$value - r$value); if(r$value < cur$value) cur = r; if(gain < 1e-3) break }
                list(br = canon(fb$par), sbr = canon(cur$par)) }, mc.cores = min(ncores, n), mc.preschedule = FALSE)
            bad = sapply(jk, inherits, "try-error"); if(any(bad)) stop(jk[bad][[1]])
            jse = function(M) sqrt((n - 1)/n*colSums(sweep(M, 2, colMeans(M))^2))
            Mb = t(sapply(jk, `[[`, "br")); Ms = t(sapply(jk, `[[`, "sbr"))
            res$se = list(type = "delete-one jackknife", br = jse(Mb), sbr = jse(Ms), jk.br = Mb, jk.sbr = Ms)
        }
        res$se$min = (proc.time()[3]-t0)/60; save(res, file = out.file)
        logf("[SE, %s] BR: %s", res$se$type, fmt(to.km(res$se$br))); logf("[SE, %s] sBR: %s; %.1f min", res$se$type, fmt(to.km(res$se$sbr)), res$se$min)
        if(!is.null(res$se$sbr.detail$eig)) logf("   eigenvalues of the penalised Hessian (sBR): %s", paste(signif(range(res$se$sbr.detail$eig), 3), collapse = " to "))
    }

    if("theta" %in% stage && !is.null(res$sbr) && is.null(res$theta)){ time.up("extremal coefficients"); t0 = proc.time()[3]
        G.br = Gam.fun(res$br$par); G.s = Gam.fun(res$sbr$par); xi.s = xi.F(res$sbr$par, G.s)
        maps = lapply(ref.sites, function(j) cbind(emp = sapply(1:D, function(i) if(i == j) 1 else emp.theta(i, j)), BR = 2*pnorm(sqrt(G.br[,j]/2)),
            sBR = unlist(mclapply(1:D, function(i) theta.sbr(G.s, xi.s, i, j), mc.cores = ncores))))
        set.seed(1); pr = t(replicate(2000, sample(D, 2)))                       # random pairs, for a global summary
        pe = apply(pr, 1, function(q) emp.theta(q[1], q[2])); pb = 2*pnorm(sqrt(G.br[pr]/2))
        ps = unlist(mclapply(seq_len(nrow(pr)), function(k) theta.sbr(G.s, xi.s, pr[k,1], pr[k,2]), mc.cores = ncores))
        mae = function(f, e) mean(abs(f - e), na.rm = TRUE)
        res$theta = list(ref.sites = ref.sites, maps = maps, pairs = pr, pairs.theta = cbind(emp = pe, BR = pb, sBR = ps),
            mae = rbind(ref = c(BR = mae(unlist(lapply(maps, function(m) m[-ref.sites, "BR"])), unlist(lapply(maps, function(m) m[-ref.sites, "emp"]))),
                                sBR = mae(unlist(lapply(maps, function(m) m[-ref.sites, "sBR"])), unlist(lapply(maps, function(m) m[-ref.sites, "emp"])))),
                        pairs = c(BR = mae(pb, pe), sBR = mae(ps, pe))), min = (proc.time()[3]-t0)/60)
        save(res, file = out.file)
        logf("[extremal coefficients] mean |fitted - empirical|: reference sites BR %.4f, sBR %.4f; 2000 random pairs BR %.4f, sBR %.4f; sBR range [%.3f, %.3f]; %.1f min",
             res$theta$mae["ref","BR"], res$theta$mae["ref","sBR"], res$theta$mae["pairs","BR"], res$theta$mae["pairs","sBR"], min(ps), max(ps), res$theta$min)
    }
}

### LaTeX table rows for all settings of this app and tag ###
if("table" %in% stage){
    files = Sys.glob(file.path(out.dir, sprintf("revision_application_anchorfree_%s*_%s.RData", app, tag)))
    num = function(x, d) mapply(function(v, k) if(is.na(v)) "--" else formatC(v, format = "f", digits = k), x, d[seq_along(x)]); dig = c(2, 3, 2, 3, rep(2, K), 2)
    logf("\n%% Model & setting & n & lambda (km) & vartheta & zeta & m & %s & level & AIC", paste(paste0("b", 1:K), collapse = " & "))
    for(f in files){ e = new.env(); load(f, e); r = e$res; if(is.null(r$sbr)) next
        se = r$se; lab = r$setting$label
        logf("BR & %s & %d & %s & %s & %.1f \\\\", lab, r$n, paste(num(to.km(r$br$par), dig[1:4]), collapse = " & "), paste(rep("--", K + 1), collapse = " & "), r$aic["BR"])
        if(!is.null(se)) logf(" & & & %s \\\\", paste0("(", num(to.km(se$br), dig[1:4]), ")", collapse = " & "))
        logf("sBR (anchor-free) & %s & %d & %s & %.1f \\\\", lab, r$n, paste(num(to.km(r$sbr$par), dig), collapse = " & "), r$aic["sBR"])
        if(!is.null(se)) logf(" & & & %s \\\\", paste0("(", num(to.km(se$sbr), dig), ")", collapse = " & "))
        if(!is.null(r$aic) && "sBR.anchored" %in% names(r$aic)) logf("%% anchored sBR (%s): AIC %.1f", r$anchored$source, r$aic["sBR.anchored"])
        if(isTRUE(r$sbr$flat.level)) logf("%% level %.1f < %g: the fit is numerically the BR limit with gamma_C; SE of the level not defined", r$sbr$par[ic], c.flat)
        if(!is.null(r$theta)) logf("%% extremal coefficients, mean |fitted - empirical| over 2000 random pairs: BR %.4f, sBR %.4f", r$theta$mae["pairs","BR"], r$theta$mae["pairs","sBR"]) }
}

### maps: empirical extremal coefficients (colour) with fitted contours (BR solid, sBR dashed) at the reference sites ###
if("plot" %in% stage){
    files = Sys.glob(file.path(out.dir, sprintf("revision_application_anchorfree_%s*_%s.RData", app, tag)))
    ux = sort(unique(round(loc.plot[,1], 4))); uy = sort(unique(round(loc.plot[,2], 4)))
    on.grid = length(ux)*length(uy) <= 20*D
    to.mat = if(on.grid) function(z){ M = matrix(NA, length(ux), length(uy)); M[cbind(match(round(loc.plot[,1], 4), ux), match(round(loc.plot[,2], 4), uy))] = z; M } else {
        ## sites not on an axis-aligned grid (Florida blocks follow the rotated radar grid): Gaussian-kernel average on a regular grid
        h = median(apply(as.matrix(dist(loc.plot)) + diag(Inf, D), 1, min)); ux = seq(min(loc.plot[,1]), max(loc.plot[,1]), length.out = 150)
        uy = seq(min(loc.plot[,2]), max(loc.plot[,2]), length.out = 150); nodes = as.matrix(expand.grid(ux, uy))
        Dm = sqrt(outer(nodes[,1], loc.plot[,1], "-")^2 + outer(nodes[,2], loc.plot[,2], "-")^2); Wk = exp(-(Dm/h)^2); inside = apply(Dm, 1, min) < h
        function(z){ v = c(Wk %*% z)/rowSums(Wk); v[!inside] = NA; matrix(v, length(ux)) } }
    on.grid = TRUE
    pdf(file.path(out.dir, sprintf("revision_application_anchorfree_%s_%s_extcoef.pdf", app, tag)), width = 10, height = 5.5)
    pal = hcl.colors(60, "YlOrRd", rev = TRUE); lev = c(1.2, 1.4, 1.6, 1.7, 1.8, 1.9)
    for(f in files){ e = new.env(); load(f, e); r = e$res; if(is.null(r$theta)) next
        par(mfrow = c(1, length(r$theta$ref.sites)), mar = c(4, 4, 3, 1))
        for(k in seq_along(r$theta$ref.sites)){ m = r$theta$maps[[k]]; j = r$theta$ref.sites[k]; zc = pmin(pmax(m[,"emp"], 1), 2)
            plot(loc.plot, col = pal[pmax(1, ceiling((zc - 1)*60))], pch = 15, cex = if(app == "florida") 1.5 else 0.6, asp = 1, xlab = "", ylab = "",
                 main = sprintf("%s, reference %d", r$setting$label, k))
            if(on.grid){ contour(ux, uy, to.mat(m[,"BR"]), levels = lev, add = TRUE, lty = 1, drawlabels = TRUE, labcex = 0.6)
                contour(ux, uy, to.mat(m[,"sBR"]), levels = lev, add = TRUE, lty = 2, drawlabels = FALSE) }
            points(loc.plot[j,,drop=FALSE], pch = 4, cex = 1.5, lwd = 2)
            points(centres.plot, pch = 16) }
    }
    dev.off(); logf("maps written (contours %s)", if(on.grid) "drawn" else "not drawn: coordinates are not on a regular grid")
}
logf("done (%.2f h)", hours())
