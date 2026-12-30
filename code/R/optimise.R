## Three-step Nelder-Mead search (as fit.model in code/legacy/exponent_functions.R) for any objective:
##   step 1: all parameters from init;
##   step 2: the loading parameters `is` from ndir random directions, the semivariogram parameters fixed at step 1;
##   step 3: the semivariogram parameters `iv`, the loading fixed at the best step-2 value;
##   then Nelder-Mead restarts on all parameters while the total objective (n.obs x mean) improves by more than tol.
## obj(par) must return Inf outside the parameter space. The state is saved to ckpt (if given) after every optimisation;
## time.up(label) is called before each optimisation.
nm.run <- function(fn, par, maxit) { if(!is.finite(fn(par))) return(list(par = par, value = Inf, evals = 1, conv = 99))   # infeasible start
    r = optim(par, fn, method = "Nelder-Mead", control = list(maxit = maxit))
    list(par = r$par, value = r$value, evals = unname(r$counts[1]), conv = r$convergence) }

search3 <- function(obj, init, iv, is, ndir = 12, dir.scale = NULL, maxit = 1000, seed = 1, dir.cores = 1, n.obs = 1, n.polish = 5, tol = 1e-3,
                    ckpt = NULL, time.up = function(label) NULL, label = "", logf = function(...) NULL){
    st = if(!is.null(ckpt) && file.exists(ckpt)) readRDS(ckpt) else list()
    keep = function() if(!is.null(ckpt)) saveRDS(st, ckpt)
    sub.fn = function(block, base) function(q){ p = base; p[block] = q; obj(p) }
    t00 = proc.time()[3]
    if(is.null(st$step1)){ time.up(paste(label, "step 1")); t0 = proc.time()[3]; st$step1 = nm.run(obj, init, maxit)
        st$step1$sec = proc.time()[3] - t0; keep(); logf("[%s] step 1: obj %.6f, %d evals, %.1f s", label, st$step1$value, st$step1$evals, st$step1$sec) }
    if(length(is) && ndir > 0){
        if(is.null(st$dirs)){ set.seed(seed); a = matrix(rnorm(ndir*length(is)), ncol = length(is))
            sc = if(is.null(dir.scale)) rep(max(1, sqrt(sum(st$step1$par[is]^2))), length(is)) else dir.scale(st$step1$par)
            st$dirs = sweep(a/sqrt(rowSums(a^2)), 2, sc, "*"); st$step2 = vector("list", ndir); keep() }
        base2 = st$step1$par
        one.dir = function(k){ t0 = proc.time()[3]; r = nm.run(sub.fn(is, base2), st$dirs[k,], maxit); p = base2; p[is] = r$par; r$par = p
            r$sec = proc.time()[3] - t0; r }
        todo = which(sapply(st$step2, is.null))
        if(length(todo) && dir.cores > 1){ time.up(paste(label, "step 2")); r = mc.check(parallel::mclapply(todo, one.dir, mc.cores = dir.cores, mc.preschedule = FALSE))
            st$step2[todo] = r; keep() }
        for(k in todo[dir.cores <= 1]){ time.up(sprintf("%s step 2, direction %d", label, k)); st$step2[[k]] = one.dir(k); keep() }
        v2 = sapply(st$step2, `[[`, "value")
        if(is.null(st$step3)){ time.up(paste(label, "step 3")); best2 = st$step2[[which.min(v2)]]; t0 = proc.time()[3]
            r = nm.run(sub.fn(iv, best2$par), best2$par[iv], maxit); p = best2$par; p[iv] = r$par; r$par = p; r$sec = proc.time()[3] - t0
            st$step3 = r; keep()
            logf("[%s] step 2: best obj %.6f (%s); step 3: obj %.6f, %d evals", label, min(v2), paste(sprintf("%.3f", v2), collapse = " "), r$value, r$evals) }
    } else if(is.null(st$step3)) st$step3 = st$step1
    if(is.null(st$polish)){ st$polish = list(); st$polish.done = n.polish <= 0 }
    cur = if(length(st$polish)) st$polish[[length(st$polish)]] else if(st$step1$value <= st$step3$value) st$step1 else st$step3
    while(!st$polish.done && length(st$polish) < n.polish){ time.up(sprintf("%s polish %d", label, length(st$polish) + 1)); t0 = proc.time()[3]
        r = nm.run(obj, cur$par, maxit); r$sec = proc.time()[3] - t0; gain = n.obs*(cur$value - r$value)
        if(!is.finite(r$value) || r$value > cur$value) r[c("par", "value")] = cur[c("par", "value")]
        st$polish[[length(st$polish) + 1]] = r; st$polish.done = !is.finite(gain) || gain < tol; cur = r; keep()
        logf("[%s] polish %d: obj %.6f (gain %.4f), %d evals", label, length(st$polish), r$value, gain, r$evals) }
    st$par = cur$par; st$value = cur$value
    ev = function(z) if(is.null(z) || is.null(z$evals)) 0 else z$evals
    st$evals = ev(st$step1) + sum(vapply(st$step2, ev, 0)) + (if(identical(st$step3, st$step1)) 0 else ev(st$step3)) + sum(vapply(st$polish, ev, 0))
    keep(); st
}

## Multistart BFGS (finite-difference gradients): (lambda, vartheta) start at init[iv], the loading parameters at N(0, b.sd^2)
## draws; BFGS restarts from the best start while the total objective improves by more than tol. Bounded parameters are
## transformed to the real line. Returns par, value, evals, conv and the values of the starts.
search.bfgs <- function(obj, init, iv, is, lb, ub, nstart = 12, b.sd = 0.5, maxit = 500, seed = 1, n.obs = 1, n.polish = 5, tol = 1e-3,
                        big = 1e10, label = "", logf = function(...) NULL, ncores = 1){
    two = is.finite(lb) & is.finite(ub); one = is.finite(lb) & !two
    to.p = function(z){ p = z; p[two] = lb[two] + (ub[two] - lb[two])*plogis(z[two]); p[one] = lb[one] + exp(z[one]); p }
    to.z = function(p){ z = p; z[two] = qlogis((p[two] - lb[two])/(ub[two] - lb[two])); z[one] = log(p[one] - lb[one]); z }
    fn = function(z){ v = obj(to.p(z)); if(is.finite(v)) v else big }; gr = fd.grad(fn, ncores)
    run = function(z0){ if(fn(z0) >= big) return(list(par = to.p(z0), value = Inf, evals = 1, conv = 99))
        r = tryCatch(optim(z0, fn, gr, method = "BFGS", control = list(maxit = maxit)), error = function(e) NULL)     # a step to a non-finite point
        if(is.null(r)) return(list(par = to.p(z0), value = Inf, evals = NA_real_, conv = 98))
        list(par = to.p(r$par), value = if(r$value >= big) Inf else r$value, evals = unname(r$counts[1] + 2*length(z0)*r$counts[2]), conv = r$convergence) }
    set.seed(seed); B = matrix(rnorm(nstart*length(is), 0, b.sd), nstart)
    starts = lapply(seq_len(nstart), function(k){ p = init; p[is] = B[k,]; run(to.z(p)) })
    v = sapply(starts, `[[`, "value"); cur = starts[[which.min(v)]]; pol = list()
    logf("[%s] BFGS starts: best obj %.6f (%s)", label, min(v), paste(sprintf("%.3f", v), collapse = " "))
    for(k in seq_len(n.polish)){ r = run(to.z(cur$par)); gain = n.obs*(cur$value - r$value); pol[[k]] = r
        if(is.finite(r$value) && r$value < cur$value) cur = r; if(!is.finite(gain) || gain < tol) break }
    list(par = cur$par, value = cur$value, conv = cur$conv, start.values = v, step1 = list(value = min(v)), step2 = list(list(value = min(v))),
         step3 = list(value = cur$value), evals = sum(sapply(starts, `[[`, "evals")) + sum(sapply(pol, `[[`, "evals")))
}

## central-difference gradient for optim, over ncores workers (NULL, optim's own differences, when ncores = 1)
fd.grad <- function(fn, ncores = 1) if(ncores > 1) function(z){ h = 1e-3; i = seq_along(z)
    v = unlist(parallel::mclapply(c(i, -i), function(j){ zz = z; zz[abs(j)] = zz[abs(j)] + sign(j)*h; fn(zz) }, mc.cores = ncores))
    (v[i] - v[-i])/(2*h) }

## BFGS from a start in parameter space; if a step reaches a non-finite point, the best point so far is returned (conv = 98)
bfgs.runner <- function(obj, lb, ub, maxit = 500, big = 1e10, ncores = 1){
    two = is.finite(lb) & is.finite(ub); one = is.finite(lb) & !two
    to.p = function(z){ p = z; p[two] = lb[two] + (ub[two] - lb[two])*plogis(z[two]); p[one] = lb[one] + exp(z[one]); p }
    to.z = function(p){ z = p; z[two] = qlogis((p[two] - lb[two])/(ub[two] - lb[two])); z[one] = log(p[one] - lb[one]); z }
    best = new.env()
    fn = function(z){ v = obj(to.p(z)); v = if(is.finite(v)) v else big; if(v < best$v){ best$v = v; best$z = z }; v }
    gr = fd.grad(fn, ncores)
    function(p0){ z0 = to.z(p0); best$v = Inf; if(fn(z0) >= big) return(list(par = p0, value = Inf, evals = 1, conv = 99))
        r = tryCatch(optim(z0, fn, gr, method = "BFGS", control = list(maxit = maxit)), error = function(e) NULL)
        if(is.null(r)) return(list(par = to.p(best$z), value = if(best$v >= big) Inf else best$v, evals = NA_real_, conv = 98))
        list(par = to.p(r$par), value = if(r$value >= big) Inf else r$value, evals = unname(r$counts[1] + 2*length(z0)*r$counts[2]), conv = r$convergence) }
}

## sBR search used for the fits of the paper. The approximation br.surrogate (code/R/model.R) identifies b up to its sign:
##   1. BFGS on obj.sur (obj with br.surrogate) from b ~ N(0, b.sd^2);
##   2. BFGS on obj from that optimum with b and with -b, keeping the better fit;
##   3. BFGS restarts while the total objective (n.obs x mean) improves by more than tol, at most n.polish times.
## Returns as search.bfgs, plus sur (fit of step 1), values (the two fits of step 2) and gap = n.obs x (worse - better).
search.surrogate <- function(obj, obj.sur, init, iv, is, lb, ub, b.sd = 0.5, maxit = 500, seed = 1, n.obs = 1, n.polish = 5, tol = 1e-3,
                             big = 1e10, label = "", logf = function(...) NULL, ncores = 1){
    run = bfgs.runner(obj, lb, ub, maxit, big, ncores)
    set.seed(seed); p0 = init; p0[is] = rnorm(length(is), 0, b.sd); sur = bfgs.runner(obj.sur, lb, ub, maxit, big, ncores)(p0)
    pm = sur$par; pm[is] = -pm[is]; pair = list(run(sur$par), run(pm))
    v = sapply(pair, `[[`, "value"); cur = pair[[which.min(v)]]; pol = list()
    logf("[%s] surrogate obj %.6f; sBR from +/-: %.6f %.6f", label, sur$value, v[1], v[2])
    for(k in seq_len(n.polish)){ r = run(cur$par); gain = n.obs*(cur$value - r$value); pol[[k]] = r
        if(is.finite(r$value) && r$value < cur$value) cur = r; if(!is.finite(gain) || gain < tol) break }
    list(par = cur$par, value = cur$value, conv = cur$conv, sur = sur[c("par", "value", "conv")], values = v, gap = n.obs*abs(diff(v)),
         step1 = list(value = min(v)), step2 = list(list(value = min(v))), step3 = list(value = cur$value),
         evals = sur$evals + sum(sapply(pair, `[[`, "evals")) + sum(sapply(pol, `[[`, "evals")))
}
