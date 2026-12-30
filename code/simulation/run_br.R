## Brown-Resnick simulation study (Supplement E.3): 300 data sets of n = 500 max-stable replicates on the 15 x 15 grid,
## gamma(h) = (|h|/lambda)^vartheta, cases 1-6: lambda in {3, 6}, vartheta in {0.5, 1, 1.5} (lambda varies fastest).
## Methods:
##   spectral_u30             spectral likelihood, events mean(z) > 30
##   block_u20, block_u30     block spectral likelihood, one 3 x 3 window centred at every site, events mean_B(z) > u
##   pairwise                 pairwise likelihood over the pairs at distance <= 2 sqrt(2)
## Fits: Nelder-Mead in transformed (lambda, vartheta) from four starts, with restarts from the best. Existing files are skipped.
##   Rscript code/simulation/run_br.R case=1 "reps=1:5"          -> results/sim_br/BR_c01_r001.rds, ...
source("code/R/utils.R"); src()
A = parse.args(list(case = 1, reps = 1, out.dir = "results/sim_br", methods = c("spectral_u30", "block_u20", "block_u30", "pairwise"),
                    maxit = 2000, n.polish = 5))
SI = readRDS("data/sim_inputs.rds"); coord = SI$coord; D = nrow(coord); D0 = as.matrix(dist(coord))
truths = as.matrix(expand.grid(lambda = c(3, 6), vartheta = c(0.5, 1, 1.5)))
n = 500; u.spec = 30; u.block = c(20, 30); blocks = tile.blocks(coord, 3, overlap = TRUE)
pairs = which(upper.tri(D0) & D0 <= 2*sqrt(2) + 1e-8, arr.ind = TRUE); stopifnot(nrow(pairs) == 2268)
set.seed(1); pairs.theta = t(replicate(60, sort(sample(D, 2))))                    # pairs for the extremal-coefficient error (as in design.R)
lb = c(0.01, 0.01); ub = c(Inf, 1.99); starts = list(c(sqrt(2), 0.5), c(sqrt(2), 1), c(4.5, 0.5), c(4.5, 1))
z.of = function(p) c(log(p[1] - 0.01), qlogis((p[2] - 0.01)/1.98)); p.of = function(z) c(0.01 + exp(z[1]), 0.01 + 1.98*plogis(z[2]))
par2model = function(q) list(Gam = vario.iso(D0, q[1], q[2]), xi = rep(0, D))
theta.br = function(q) 2*pnorm(sqrt(vario.iso(D0, q[1], q[2])[pairs.theta]/2))  # Brown-Resnick extremal coefficient
seed.of = function(case, rep) 4e7 + 1e4*case + rep

## Brown-Resnick bivariate log density (ldens.pair of code/R/model.R at xi = 0, in closed form): a = sqrt(2 gamma),
## q1 = a/2 + log(x2/x1)/a, q2 = a/2 - log(x2/x1)/a; V = Phi(q1)/x1 + Phi(q2)/x2, -V_1 = Phi(q1)/x1^2, -V_2 = Phi(q2)/x2^2,
## -V_12 = phi(q1)/(a x1^2 x2); log f = -V + log(V_1 V_2 - V_12)
ldens.pair.br = function(x1, x2, a){ w = log(x2/x1); q1 = a/2 + w/a; q2 = a/2 - w/a; F1 = pnorm(q1); F2 = pnorm(q2)
    -(F1/x1 + F2/x2) + log(F1*F2/(x1*x2)^2 + exp(dnorm(q1, log = TRUE) - log(a) - 2*log(x1) - log(x2))) }
obj.pairwise.br = function(Z){ x1 = c(Z[, pairs[,1]]); x2 = c(Z[, pairs[,2]]); ip = rep(seq_len(nrow(pairs)), each = nrow(Z))
    function(q){ if(any(q < lb | q > ub)) return(Inf); v = ldens.pair.br(x1, x2, sqrt(2*vario.iso(D0[pairs], q[1], q[2]))[ip])
        if(all(is.finite(v))) -mean(v) else Inf } }

fit.br = function(obj, n.obs){ t0 = proc.time()[3]; fn = function(z){ v = n.obs*obj(p.of(z)); if(is.finite(v)) v else 1e15 }
    run = function(p0){ r = optim(z.of(p0), fn, method = "Nelder-Mead", control = list(reltol = 1e-14, maxit = A$maxit))
        list(par = p.of(r$par), value = r$value/n.obs, conv = r$convergence, evals = unname(r$counts[1])) }
    st = lapply(starts, run); v = sapply(st, `[[`, "value"); cur = st[[which.min(v)]]; npol = 0; evals = sum(sapply(st, `[[`, "evals"))
    for(k in seq_len(A$n.polish)){ r = run(cur$par); npol = k; gain = n.obs*(cur$value - r$value); evals = evals + r$evals
        if(is.finite(r$value) && r$value < cur$value) cur = r; if(!is.finite(gain) || gain < 1e-3) break }
    list(est = setNames(cur$par, c("lambda", "vartheta")), value = cur$value, conv = cur$conv, start.values = v,
         start.est = t(sapply(st, `[[`, "par")), n.polish = npol, evals = evals, sec = unname(proc.time()[3] - t0), n.obs = n.obs,
         theta.mae = mean(abs(theta.br(cur$par) - theta0))) }

dir.create(A$out.dir, recursive = TRUE, showWarnings = FALSE)
tru = truths[A$case,]; M0 = par2model(tru); theta0 = theta.br(tru)
for(rep in A$reps){
    f = file.path(A$out.dir, sprintf("BR_c%02d_r%03d.rds", A$case, rep)); if(file.exists(f)) next
    seed = seed.of(A$case, rep); RNGkind("L'Ecuyer-CMRG"); set.seed(seed); t0 = proc.time()[3]
    Z = simu.maxstable(n, make.sampler(M0$Gam, M0$xi)); info = list(sim.sec = unname(proc.time()[3] - t0)); fits = list()
    sel = rowMeans(Z) > u.spec; info$n.exc.u30 = sum(sel)
    if("spectral_u30" %in% A$methods){ if(sum(sel) < 3) sel = rank(-rowMeans(Z)) <= 3
        fits$spectral_u30 = fit.br(obj.spectral(make.ll(Z[sel,,drop = FALSE]/u.spec), par2model, lb, ub), sum(sel)) }
    for(u in u.block){ nm = sprintf("block_u%g", u); bd = block.data(Z, blocks, u); info[[sprintf("n.block.u%g", u)]] = bd$n
        if(nm %in% A$methods) fits[[nm]] = fit.br(obj.spectral(make.ll.block(bd), par2model, lb, ub), bd$n) }
    if("pairwise" %in% A$methods) fits$pairwise = fit.br(obj.pairwise.br(Z), n*nrow(pairs))
    saveRDS(list(exp = "BR", case = A$case, rep = rep, seed = seed, truth = tru, info = info, fits = fits, n = n, n.pairs = nrow(pairs)), f)
    logf("BR case %d rep %d: %s | sim %.0fs, %.1f min", A$case, rep,
         paste(sprintf("%s [%s] %.0fs", names(fits), sapply(fits, function(z) paste(sprintf("%.2f", z$est), collapse = " ")), sapply(fits, `[[`, "sec")), collapse = "; "),
         info$sim.sec, (proc.time()[3] - t0)/60)
}
