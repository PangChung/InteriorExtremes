## Trial: simulation study of the penalised estimator of revision_application_anchorfree.R, against the search of the first version.
##   Rscript code/legacy/revision_trials/revision_sim_anchorfree.R cases=5 nrep=300 phase=0:2
rm(list = ls())
cases = 1:12; nrep = 300; n.sim = 2000; u.vals = c(30,100); k.rp = 67; data.types = c("ms","rp"); pen.scales = 2.5; ndir = 12
ncores = as.integer(Sys.getenv("PBS_NCPUS", unset = "12")); phase = 0:2; tag = "hpc"; stem = NULL; sim.file = NULL; rp.file = NULL; out.file = NULL
max.hours = Inf; fit.files = NULL
for (arg in commandArgs(TRUE)) eval(parse(text = arg))
T0 = proc.time()[3]
stop.if.late <- function(){ if((proc.time()[3] - T0)/3600 > max.hours){
    cat(sprintf("max.hours = %g reached: progress saved; repeat the command to resume\n", max.hours)); quit(save = "no", status = 3) } }
if(is.null(stem)) stem = sprintf("data/legacy/revision_sim_anchorfree_%s", tag)        # prefix of all output files
if(is.null(sim.file)) sim.file = sprintf("%s_ms_samples_n%d.RData", stem, n.sim)
if(is.null(rp.file))  rp.file  = sprintf("%s_rp_samples_k%d.RData", stem, k.rp)
if(is.null(out.file)) out.file = sprintf("%s_fits.RData", stem)
suppressMessages(library(parallel)); RNGkind("L'Ecuyer-CMRG")
logf <- function(...) {cat(sprintf(...), "\n"); flush.console()}
load("data/legacy/revision_sim_anchorfree_inputs.RData")      # basis, P.true, fit.model.archived, fig4.estimates

### design and model ###
d = 15; coord = as.matrix(expand.grid(1:d, 1:d)); D = nrow(coord); D0 = as.matrix(dist(coord)); a0 = c(0,0)
Gam <- function(th) (D0/th[1])^th[2]
gA  <- function(th,a) (sqrt((coord[,1]-a[1])^2 + (coord[,2]-a[2])^2)/th[1])^th[2]
SigA <- function(th,a) { g = gA(th,a); outer(g,g,"+") - Gam(th) }                     # covariance anchored at a (paper; truths)
xiA3 <- function(th,b3,G) { et = c(basis %*% b3); s = 1 - sum(et*(G %*% et)); (sum(gA(th,a0)*et) - c(G %*% et))/sqrt(s) }   # paper
xiF3 <- function(th,b3,lev,G){ et = c(basis %*% b3); s = 1 - sum(et*(G %*% et)); lev - c(G %*% et)/sqrt(s) }                # anchor-free
alpha2delta <- function(par){ alpha = par[[2]]; sigma = par[[1]]; list(sigma, c(sigma %*% alpha)/sqrt(c(1 + alpha %*% sigma %*% alpha))) }
## log spectral density of angles X (rows sum to 1) for the sBR model with variogram matrix G and loading field xi
ll.all <- function(G,xi,X){
    m = nrow(X); o = 2:D; gi = G[o,1]; R = tryCatch(chol(outer(gi,gi,"+") - G[o,o]),error=function(e) NULL); if(is.null(R)) return(rep(-Inf,m))
    lf = pnorm(xi,log.p=TRUE); Zc = log(X[,o,drop=FALSE]) - log(X[,1]) + rep(gi + lf[o] - lf[1],each=m); W = backsolve(R,t(Zc),transpose=TRUE)
    v = backsolve(R,xi[o]-xi[1],transpose=TRUE); k = 1 - sum(v^2); if(!is.finite(k) || k <= 0) return(rep(-Inf,m))
    al = backsolve(R,v)/sqrt(k)
    -0.5*colSums(W^2) - sum(log(diag(R))) - (D-1)/2*log(2*pi) + pnorm(c(Zc %*% al) + xi[1]/sqrt(k),log.p=TRUE) - lf[1] - rowSums(log(X)) - log(X[,1])
}
cond.term <- function(g,xk,xo){                                                          # bivariate extremal coefficient pieces
    lk = pnorm(xk,log.p=TRUE); lo = pnorm(xo,log.p=TRUE); dd = xk - xo; s = sqrt(2*g - dd^2)
    integrate(function(p) pnorm((lo - lk + g - dd*qnorm(log(p) + lk,log.p=TRUE))/s),0,1,rel.tol=1e-8,subdivisions=500L)$value
}
set.seed(1); pairs = t(replicate(60, sort(sample(D,2))))
theta.vec <- function(G,xi) apply(pairs,1,function(p) cond.term(G[p[1],p[2]],xi[p[1]],xi[p[2]]) + cond.term(G[p[1],p[2]],xi[p[2]],xi[p[1]]))

### exact samplers (latent truncated normal drawn by inversion) ###
lat <- function(par){ delta = par[[2]]; sigma = par[[1]]
    list(delta = delta, sigma = sigma, n = nrow(sigma), a = log(2) + diag(sigma)/2 + pnorm(delta, log.p = TRUE),
         Lc = t(chol(sigma - outer(delta, delta))), ldel = pnorm(delta, log.p = TRUE)) }
draw <- function(L, j){ t0 = -qnorm(log(runif(1)) + L$ldel[j], log.p = TRUE); c(L$delta*t0 + L$Lc %*% rnorm(L$n)) + L$sigma[,j] }
simu.maxstable <- function(m, par){ L = lat(par); n = L$n
    one <- function(i){ r = rexp(1); z = exp(draw(L,1) - L$a); z = z/z[1]/r
        for(j in 2:n){ r = rexp(1)
            while(1/r > z[j]){ zt = exp(draw(L,j) - L$a); zt = zt/zt[j]/r
                if(!any(zt[1:(j-1)] > z[1:(j-1)])) z = pmax(z, zt); r = r + rexp(1) } }
        z }
    matrix(unlist(lapply(1:m, one)), byrow = TRUE, ncol = n) }
simu.rpareto.angles <- function(m, par){ L = lat(par)
    t(sapply(1:m, function(i){ j = sample.int(L$n, 1); x0 = draw(L, j); v = exp(x0 - L$a - (x0[j] - L$a[j])); v/sum(v) })) }

### estimators: the three-step search of the first version ###
fit3 <- function(Z, thres, arm, seed){ e = new.env()
    scale = if(arm == "PA") NA else as.numeric(sub("F3p_s", "", arm))
    e$intensity_logskew <- if(arm == "PA") function(data, par, log = TRUE, ncores = NULL){ th = par$sigma; G = Gam(th)
            val = ll.all(G, xiA3(th, par$alpha, G), data); if(all(is.finite(val))) val else rep(-1e10, length(val)) } else
        function(data, par, log = TRUE, ncores = NULL){ th = par$sigma; q = par$alpha; G = Gam(th)
            val = ll.all(G, xiF3(th, c(1,q[1:2]), q[3], G), data) - sum(log1p((q[1:2]/scale)^2))/nrow(data)
            if(all(is.finite(val))) val else rep(-1e10, length(val)) }
    e$mcmapply <- function(FUN, ..., MoreArgs = NULL, mc.cores = 1, mc.set.seed = TRUE, SIMPLIFY = TRUE) mapply(FUN, ..., MoreArgs = MoreArgs, SIMPLIFY = SIMPLIFY)
    fm = fit.model.archived; environment(fm) = e; set.seed(seed)
    invisible(capture.output(f <- fm(data=Z, loc=coord, init=c(1,1,0,0,0), fixed=rep(FALSE,5), basis=basis, thres=thres, model="logskew",
        FUN=function(loc,par) par, alpha.func=function(par,b.mat) par, ncores=ndir, maxit=1000, method="Nelder-Mead",
        lb=c(0.01,0.01,rep(-Inf,3)), ub=c(Inf,1.99,rep(Inf,3)), hessian=FALSE, opt=TRUE, trace=FALSE, step2=TRUE, idx.para=1:2)))
    p = f$par; th = p[1:2]; G = Gam(th)
    if(arm == "PA") list(th=th, b=p[4:5]/p[3], xi=xiA3(th, p[3:5], G), G=G, par=p) else list(th=th, b=p[3:4], xi=xiF3(th, c(1,p[3:4]), p[5], G), G=G, par=p) }
arms = c("PA", sprintf("F3p_s%g", pen.scales))

### (0) simulate ###
if(0 %in% phase){
    sim <- function(file, type){ S = if(file.exists(file)) {load(file); S} else list()
        todo = expand.grid(rep = 1:nrep, case = cases); todo = todo[!paste0(todo$case,"_",todo$rep) %in% names(S),]; t0 = proc.time()[3]
        if(nrow(todo)) for(chunk in split(seq_len(nrow(todo)), ceiling(seq_len(nrow(todo))/(4*ncores)))){
            new = mclapply(chunk, function(i){ case = todo$case[i]; rep = todo$rep[i]
                par = alpha2delta(list(SigA(P.true[case,1:2],a0), c(basis %*% c(1,P.true[case,4:5]))))
                if(type == "ms"){ set.seed(7e7 + 1000*case + rep); Z = simu.maxstable(n.sim, par); mz = rowMeans(Z); keep = mz > min(u.vals)
                    list(case=case, rep=rep, Z=Z[keep,,drop=FALSE], n.exc=sapply(u.vals, function(u) sum(mz > u))) } else {
                    set.seed(8e7 + 1000*case + rep); r = 1/runif(k.rp); list(case=case, rep=rep, Z=D*r*simu.rpareto.angles(k.rp, par), n.exc=k.rp) } },
                mc.cores=ncores, mc.set.seed=FALSE, mc.preschedule=FALSE)
            names(new) = paste0(todo$case[chunk],"_",todo$rep[chunk]); S[names(new)] = new; save(S, file=file)
            logf("%s: simulated %d of %d data sets (%.1f min)", type, max(chunk), nrow(todo), (proc.time()[3]-t0)/60); stop.if.late() }
        invisible(NULL) }
    if("ms" %in% data.types) sim(sim.file, "ms")
    if("rp" %in% data.types) sim(rp.file, "rp")
}

### (1) fit ###
if(1 %in% phase){
    SS = list(); if("ms" %in% data.types){ e1 = new.env(); load(sim.file, e1); SS$ms = e1$S }; if("rp" %in% data.types){ e2 = new.env(); load(rp.file, e2); SS$rp = e2$S }
    R = if(file.exists(out.file)) {load(out.file); R} else list()
    sel = function(S) names(S)[sapply(S, function(s) s$case %in% cases && s$rep <= nrep)]
    jobs = NULL
    if(!is.null(SS$ms)) jobs = rbind(jobs, expand.grid(data="ms", key=sel(SS$ms), u=u.vals, arm=arms, stringsAsFactors=FALSE))
    if(!is.null(SS$rp)) jobs = rbind(jobs, expand.grid(data="rp", key=sel(SS$rp), u=1, arm=arms, stringsAsFactors=FALSE))   # u = 1 keeps all (mean = radius > 1)
    id = paste(jobs$data, jobs$arm, jobs$u, jobs$key); todo = which(!id %in% names(R)[!sapply(R,is.character)]); t0 = proc.time()[3]
    fit.one <- function(job){ s = SS[[job$data]][[job$key]]; t1 = proc.time()[3]
        f = fit3(s$Z, job$u, job$arm, 1000000 + 1000*s$case + s$rep)
        th0 = P.true[s$case,1:2]; b0 = P.true[s$case,4:5]; G0 = Gam(th0); xi0 = xiA3(th0, c(1,b0), G0)
        list(data=job$data, key=job$key, case=s$case, rep=s$rep, u=job$u, arm=job$arm, n.exc=sum(rowMeans(s$Z) > job$u), par=f$par,
             est=c(lambda=f$th[1], vartheta=f$th[2], b1=f$b[1], b2=f$b[2]), mae.theta=mean(abs(theta.vec(f$G,f$xi) - theta.vec(G0,xi0))),
             rmse.xi=sqrt(mean((f$xi-xi0)^2)), time=unname(proc.time()[3]-t1)) }
    if(length(todo)) for(chunk in split(todo, ceiling(seq_along(todo)/(4*ncores)))){
        new = mclapply(chunk, function(i) tryCatch(fit.one(jobs[i,]), error=function(e) conditionMessage(e)), mc.cores=ncores, mc.set.seed=FALSE, mc.preschedule=FALSE)
        R[id[chunk]] = new; save(R, file=out.file)
        logf("fitted %d of %d (%.1f min)", match(tail(chunk,1),todo), length(todo), (proc.time()[3]-t0)/60); stop.if.late() }
}

### (2) report and figures ###
if(2 %in% phase){
    if(is.null(fit.files)) fit.files = out.file                                  # several files (e.g. one per case) are merged
    R = list(); for(f in fit.files){ e = new.env(); load(f, e); R = c(R, e$R[setdiff(names(e$R), names(R))]) }
    logf("report: %d fit file(s), %d fits", length(fit.files), length(R))
    bad = sapply(R,is.character); if(any(bad)) { logf("%d failed fits:", sum(bad)); print(unique(unlist(R[bad]))) }
    R = R[!bad]; R = R[sapply(R, function(o) o$case %in% cases && o$rep <= nrep && o$arm %in% arms)]
    nm = c("lambda","vartheta","b1","b2"); lab = c(lambda=expression(lambda), vartheta=expression(vartheta), b1=expression(b[1]), b2=expression(b[2]))
    rat <- function(d1,d0,strata,B=4000){ r = sqrt(mean(d1^2)/mean(d0^2)); idx = split(seq_along(d1),strata)
        bt = replicate(B,{ i = unlist(lapply(idx,function(g) g[sample.int(length(g),replace=TRUE)])); sqrt(mean(d1[i]^2)/mean(d0[i]^2)) })
        sprintf("%.2f [%.2f,%.2f]", r, quantile(bt,0.025), quantile(bt,0.975)) }
    logf("Anchor-free sBR simulation (%s): arms %s; truths = the 12 anchored truths of Figure 4", tag, paste(arms, collapse=", "))
    settings = list(); if(any(sapply(R,`[[`,"data") == "ms")) for(u in u.vals) settings[[length(settings)+1]] = list(data="ms", u=u)
    if(any(sapply(R,`[[`,"data") == "rp")) settings[[length(settings)+1]] = list(data="rp", u=1)
    pdf(sprintf("%s_boxplots.pdf", stem), width = 11, height = 7.5)
    for(st in settings){
        A = list(); for(arm in arms){ r = R[sapply(R, function(o) o$data == st$data && o$u == st$u && o$arm == arm)]; if(!length(r)) next
            A[[arm]] = t(sapply(r, function(o) c(case=o$case, n.exc=o$n.exc, o$est, mae.theta=o$mae.theta, rmse.xi=o$rmse.xi))); rownames(A[[arm]]) = sapply(r,`[[`,"key") }
        keys = Reduce(intersect, lapply(A, rownames)); if(!length(keys)) next; A = lapply(A, function(a) a[keys,,drop=FALSE]); cs = A[[1]][,"case"]
        tr = cbind(P.true[cs,1:2], P.true[cs,4:5]); colnames(tr) = nm; ttl = if(st$data == "ms") sprintf("max-stable, u = %g", st$u) else sprintf("r-Pareto, k = %d", k.rp)
        logf("\n================ %s: %d data sets (%s per case); exceedances median %g [%g, %g] ================", ttl, length(keys),
             paste(unique(range(table(cs))), collapse="-"), median(A[[1]][,"n.exc"]), min(A[[1]][,"n.exc"]), max(A[[1]][,"n.exc"]))
        logf("per case: bias (sd) [median error, IQR] rmse")
        for(case in sort(unique(cs))){ i = cs == case
            logf("case %2d (lambda %g, vartheta %g, b1 %g, b2 %g; %d data sets)", case, P.true[case,1], P.true[case,2], P.true[case,4], P.true[case,5], sum(i))
            for(arm in names(A)) logf("   %-8s %s", arm, paste(sapply(nm, function(j){ e = A[[arm]][i,j] - tr[i,j]
                sprintf("%s %6.3f(%5.3f)[%6.3f,%5.3f] %5.3f", j, mean(e), sd(e), median(e), IQR(e), sqrt(mean(e^2))) }), collapse=" | ")) }
        logf("pooled summaries: RMSE | median absolute error | mean relative bias (lambda, vartheta) | runaways (max |b err| > 2) | extremal coef. MAE (rms)")
        for(arm in names(A)){ E = A[[arm]][,nm] - tr
            logf("   %-8s %s | %s | %+.3f %+.3f | %d/%d | %.4f", arm, paste(sprintf("%.3f", sqrt(colMeans(E^2))), collapse=" "),
                 paste(sprintf("%.3f", apply(abs(E),2,median)), collapse=" "), mean(E[,1]/tr[,1]), mean(E[,2]/tr[,2]),
                 sum(apply(abs(E[,3:4]),1,max) > 2), length(keys), sqrt(mean(A[[arm]][,"mae.theta"]^2))) }
        if("PA" %in% names(A)) for(arm in setdiff(names(A), "PA")) logf("pooled RMSE ratio %s/PA (case-stratified bootstrap): %s | extremal coef. %s", arm,
            paste(sapply(nm, function(j) sprintf("%s %s", j, rat(A[[arm]][,j]-tr[,j], A$PA[,j]-tr[,j], cs))), collapse=" | "), rat(A[[arm]][,"mae.theta"], A$PA[,"mae.theta"], cs))
        ## Figure-4-style boxplots of the estimation errors per case (outliers beyond the plotting range are marked at the edge)
        par(mfrow = c(2,2), mar = c(4,4.5,2.5,1)); na = length(A); cols = c("grey85", "steelblue", "darkorange", "seagreen", "orchid")[seq_len(na)]
        for(j in nm){ e = lapply(names(A), function(arm) split(A[[arm]][,j] - tr[,j], cs)); k = length(unique(cs))
            at = unlist(lapply(seq_len(k), function(c0) (c0-1)*(na+1) + seq_len(na)))
            yl = range(unlist(lapply(e, function(ea) sapply(ea, quantile, c(0.02, 0.98))))); yl = yl + c(-1,1)*0.05*diff(yl)
            vals = lapply(unlist(lapply(seq_len(k), function(c0) lapply(e, `[[`, c0)), recursive=FALSE), function(v) pmin(pmax(v, yl[1]), yl[2]))
            boxplot(vals, at=at, col=rep(cols, k), xaxt="n", ylim=yl, ylab=lab[[j]], xlab="case", cex=0.5, main=sprintf("%s: error in %s", ttl, j))
            axis(1, at=(seq_len(k)-1)*(na+1) + (na+1)/2, labels=sort(unique(cs))); abline(h=0, lty=2)
            if(j == "lambda") legend("topright", fill=cols, legend=sub("^PA$", "paper (anchored)", sub("^F3p_s", "anchor-free, s = ", names(A))), bty="n", cex=0.8) }
    }
    dev.off()
    logf("median time per fit (s): %s", paste(sapply(arms, function(a) sprintf("%s %.0f", a, median(sapply(R[sapply(R,`[[`,"arm")==a], `[[`, "time")))), collapse=", "))
    logf("done")
}
