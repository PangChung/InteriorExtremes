## One simulation task: experiment exp, one case and the replicates reps (E3: also the risk functional p). Each replicate simulates
## a data set, fits every method and saves <out.dir>/<exp>/<exp>[_p<p>]_c<case>_r<rep>.rds; existing files are skipped.
##   Rscript code/simulation/run_task.R exp="'E2'" case=5 "reps=1:5"
##   Rscript code/simulation/run_task.R exp="'E3'" p=3 case=5 "reps=1:5"
## Methods (design in design.R):
##   spectral_u<u>, spectral   spectral likelihood
##   pairwise                  pairwise likelihood (E1)
##   block_u<u>, block5_u<u>   block spectral likelihood with 3 x 3 (E1, E2) and 5 x 5 (E2) windows, with joint sandwich covariance
##   score                     gradient score matching (E3)
source("code/R/utils.R"); src(); source("code/simulation/design.R")
A = parse.args(list(exp = "E2", case = 1, reps = 1, p = 1, maxit = 1000, n.polish = 5, out.dir = "results/sim_nl", methods = NULL, b.sd = 0.5))
want = function(m) is.null(A$methods) || m %in% A$methods   # methods: names of the fits to run (default all)
dir.create(file.path(A$out.dir, A$exp), recursive = TRUE, showWarnings = FALSE)
tru = truth.of(A$exp, A$case); M0 = par2model(to.int(tru)); theta0 = theta.pairs(M0$Gam, M0$xi, pairs.theta)
## mk(par2model) builds the objective from the data, for the model and for its Brown-Resnick approximation
fit.one = function(mk, n.obs, seed, label, start = init){ t0 = proc.time()[3]
    st = search.surrogate(mk(par2model), mk(function(q) br.surrogate(par2model(q))), start, iv, ib, lb, ub, b.sd = A$b.sd, maxit = A$maxit,
                          seed = seed, n.obs = n.obs, n.polish = A$n.polish, label = label)
    M = par2model(st$par)
    list(est = setNames(to.par(st$par), par.names), value = st$value, evals = st$evals, sec = unname(proc.time()[3] - t0), n.obs = n.obs,
         theta.mae = mean(abs(theta.pairs(M$Gam, M$xi, pairs.theta) - theta0)),
         mirror = list(sur = st$sur, values = st$values, gap = st$gap)) }
## joint sandwich covariance of the block fits of one replicate (rows of Z as clusters), for phi.of of design.R (delta method)
block.sandwich = function(fits, bds){ t0 = proc.time()[3]; qs = lapply(names(bds), function(nm) to.int(fits[[nm]]$est))
    G = Map(function(bd, q){ ll = make.ll.block(bd); cl.scores(function(t){ M = par2model(t); ll(scale.vario(M$Gam, M$xi), M$xi) }, q, bd$row) }, bds, qs)
    V = godambe.cov(G); phi = lapply(qs, phi.of); nm = paste0(rep(names(bds), each = length(phi[[1]])), ":", names(phi[[1]]))
    if(!is.null(V)){ Js = lapply(qs, function(q) numDeriv::jacobian(phi.of, q, method = "simple")); Jm = matrix(0, sum(sapply(Js, nrow)), sum(sapply(Js, ncol)))
        for(i in seq_along(Js)) Jm[(i - 1)*nrow(Js[[1]]) + seq_len(nrow(Js[[i]])), (i - 1)*ncol(Js[[1]]) + seq_len(ncol(Js[[i]]))] = Js[[i]]; V = Jm %*% V %*% t(Jm); dimnames(V) = list(nm, nm) }
    list(phi = setNames(unlist(phi), nm), cov = V, methods = names(bds), clusters = length(unique(unlist(lapply(bds, `[[`, "row")))), sec = unname(proc.time()[3] - t0)) }
spectral.data = function(Z, sel, u){ if(sum(sel) < 3) sel = rank(-rowMeans(Z)) <= 3; list(X = Z[sel,,drop=FALSE]/u, n = sum(sel)) }

for(rep in A$reps){
    f = file.path(A$out.dir, A$exp, sprintf("%s%s_c%02d_r%03d.rds", A$exp, if(A$exp == "E3") paste0("_p", A$p) else "", A$case, rep))
    if(file.exists(f)) next
    seed = seed.of(A$exp, A$case, rep, if(A$exp == "E3") A$p else 0); RNGkind("L'Ecuyer-CMRG"); set.seed(seed)
    S = make.sampler(M0$Gam, M0$xi); t0 = proc.time()[3]; fits = list(); info = list(); bds = list(); sand = NULL
    if(A$exp %in% c("E1", "E2")){
        Z = simu.maxstable(design[[A$exp]]$n, S); info$sim.sec = unname(proc.time()[3] - t0); mz = rowMeans(Z)
        for(u in design[[A$exp]]$u){ sd = spectral.data(Z, mz > u, u); info[[sprintf("n.exc.u%g", u)]] = sd$n; if(!want(sprintf("spectral_u%g", u))) next
            fits[[sprintf("spectral_u%g", u)]] = fit.one(function(m) obj.spectral(make.ll(sd$X), m, lb, ub), sd$n, seed + 1, sprintf("u%g", u)) }
        if(A$exp == "E1" && want("pairwise")) fits$pairwise = fit.one(function(m) obj.pairwise(Z, pairs.E1, m, lb, ub), nrow(Z)*nrow(pairs.E1), seed + 2, "pairwise")
        for(u in design[[A$exp]]$u.block){ nm = sprintf("block_u%g", u); if(!want(nm)) next; bd = block.data(Z, blocks.sim, u); info[[sprintf("n.block.u%g", u)]] = bd$n
            fits[[nm]] = fit.one(function(m) obj.spectral(make.ll.block(bd), m, lb, ub), bd$n, seed + 3, nm, init.block); bds[[nm]] = bd }
        for(u in design[[A$exp]]$u.block5){ nm = sprintf("block5_u%g", u); if(!want(nm)) next; bd = block.data(Z, blocks.sim5, u); info[[sprintf("n.block5.u%g", u)]] = bd$n
            fits[[nm]] = fit.one(function(m) obj.spectral(make.ll.block(bd), m, lb, ub), bd$n, seed + 4, nm, init.block5); bds[[nm]] = bd }
        if(length(bds)) sand = block.sandwich(fits, bds)
    } else {
        sim = simu.rpareto(design$E3$n, S, A$p); X = sim$X; info$sim.sec = unname(proc.time()[3] - t0); info$acc = sim$acc
        r0 = r.p(X, 1); u0 = max(quantile(r0, design$E3$q, names = FALSE), 1); sd = spectral.data(X, r0 > u0, u0); info$n.spectral = sd$n
        if(want("spectral")) fits$spectral = fit.one(function(m) obj.spectral(make.ll(sd$X), m, lb, ub), sd$n, seed + 1, "spectral")
        rp = r.p(X, A$p); up = quantile(rp, design$E3$q, names = FALSE); Xs = X[rp > up,,drop=FALSE]/up; info$n.score = nrow(Xs)
        if(want("score")) fits$score = fit.one(function(m) obj.score(Xs, A$p, m, lb, ub), nrow(Xs), seed + 2, "score")
    }
    saveRDS(list(exp = A$exp, p = if(A$exp == "E3") A$p else NA, case = A$case, rep = rep, seed = seed, truth = tru, info = info, fits = fits, sandwich = sand,
                 settings = A[c("maxit", "n.polish", "b.sd")]), f)
    logf("%s case %d rep %d%s: %s | %.1f min", A$exp, A$case, rep, if(A$exp == "E3") sprintf(" p %g", A$p) else "",
         paste(sprintf("%s [%s] %.0fs", names(fits), sapply(fits, function(z) paste(sprintf("%.2f", z$est), collapse = " ")), sapply(fits, `[[`, "sec")), collapse = "; "),
         (proc.time()[3] - t0)/60)
}
