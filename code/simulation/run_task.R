## One simulation task: experiment exp, one case and the replicates reps (E3: also the risk functional p). Each replicate simulates
## a data set, fits every method and saves <out.dir>/<exp>/<exp>[_p<p>]_c<case>_r<rep>.rds; existing files are skipped.
##   Rscript code/simulation/run_task.R "exp='E2'" case=5 reps=1:5
##   Rscript code/simulation/run_task.R "exp='E3'" p=3 case=5 reps=1:5
## Methods (design in design.R): spectral_u<u> and spectral (spectral likelihood), pairwise, block_u<u> and block5_u<u> (block spectral
## likelihood with 3 x 3 and 5 x 5 windows, with sandwich standard errors) and score (gradient score matching).
source("code/R/utils.R"); src(); source("code/simulation/design.R")
A = parse.args(list(exp = "E2", case = 1, reps = 1, p = 1, out.dir = "results/sim_nl", methods = NULL))
want = function(m) is.null(A$methods) || m %in% A$methods           # methods: names of the fits to run (default all)
dir.create(file.path(A$out.dir, A$exp), recursive = TRUE, showWarnings = FALSE)
tru = truth.of(A$exp, A$case); M0 = par2model(tru); theta0 = theta.pairs(M0$Gam, M0$xi, pairs.theta)
## mk(par2model) builds the objective from the data
fit.one = function(mk, n.obs, seed, start = init){ t0 = proc.time()[3]
    st = fit.sbr(mk(par2model), mk(function(q) start.model(par2model(q))), start, ib, lb, ub, n.obs, seed); M = par2model(st$par)
    list(est = setNames(st$par, par.names), value = st$value, sec = unname(proc.time()[3] - t0), n.obs = n.obs, theta.mae = mean(abs(theta.pairs(M$Gam, M$xi, pairs.theta) - theta0))) }
fit.block = function(Z, blocks, u, seed, start){ bd = block.data(Z, blocks, u); ll = make.ll.block(bd); z = fit.one(function(m) obj.spectral(ll, m, lb, ub), bd$n, seed, start)
    z$se = setNames(sandwich.se(function(q){ M = par2model(q); ll(scale.vario(M$Gam, M$xi), M$xi) }, z$est, bd$row), par.names); z }
spectral.data = function(Z, sel, u){ if(sum(sel) < 3) sel = rank(-rowMeans(Z)) <= 3; list(X = Z[sel,,drop=FALSE]/u, n = sum(sel)) }

for(rep in A$reps){
    f = file.path(A$out.dir, A$exp, sprintf("%s%s_c%02d_r%03d.rds", A$exp, if(A$exp == "E3") paste0("_p", A$p) else "", A$case, rep)); if(file.exists(f)) next
    seed = seed.of(A$exp, A$case, rep, if(A$exp == "E3") A$p else 0); RNGkind("L'Ecuyer-CMRG"); set.seed(seed)
    S = make.sampler(M0$Gam, M0$xi); t0 = proc.time()[3]; fits = list(); g = design[[A$exp]]
    if(A$exp != "E3"){ Z = simu.maxstable(g$n, S)
        for(u in g$u){ nm = sprintf("spectral_u%g", u); if(!want(nm)) next; sd = spectral.data(Z, rowMeans(Z) > u, u)
            fits[[nm]] = fit.one(function(m) obj.spectral(make.ll(sd$X), m, lb, ub), sd$n, seed + 1) }
        if(A$exp == "E1" && want("pairwise")) fits$pairwise = fit.one(function(m) obj.pairwise(Z, pairs.E1, m, lb, ub), nrow(Z)*nrow(pairs.E1), seed + 2)
        for(u in g[["u.block"]]){ nm = sprintf("block_u%g", u); if(want(nm)) fits[[nm]] = fit.block(Z, blocks3, u, seed + 3, init3) }
        for(u in g[["u.block5"]]){ nm = sprintf("block5_u%g", u); if(want(nm)) fits[[nm]] = fit.block(Z, blocks5, u, seed + 4, init5) }
    } else { X = simu.rpareto(g$n, S, A$p)$X
        r0 = r.p(X, 1); u0 = max(quantile(r0, g$q, names = FALSE), 1); sd = spectral.data(X, r0 > u0, u0)
        if(want("spectral")) fits$spectral = fit.one(function(m) obj.spectral(make.ll(sd$X), m, lb, ub), sd$n, seed + 1)
        rp = r.p(X, A$p); up = quantile(rp, g$q, names = FALSE); Xs = X[rp > up,,drop=FALSE]/up
        if(want("score")) fits$score = fit.one(function(m) obj.score(Xs, A$p, m, lb, ub), nrow(Xs), seed + 2) }
    saveRDS(list(exp = A$exp, p = if(A$exp == "E3") A$p else NA, case = A$case, rep = rep, seed = seed, truth = tru, fits = fits), f)
    logf("%s case %d rep %d%s: %s | %.1f min", A$exp, A$case, rep, if(A$exp == "E3") sprintf(" p %g", A$p) else "",
         paste(sprintf("%s [%s]", names(fits), sapply(fits, function(z) paste(sprintf("%.2f", z$est), collapse = " "))), collapse = "; "), (proc.time()[3] - t0)/60) }
