## Maximisation of the likelihoods. obj(par) is the mean negative log-likelihood, Inf outside the parameter space; n.obs is the number of
## terms, so that n.obs x obj is the total. A fit is restarted from its optimum until the total improves by less than tol.
restart <- function(run, cur, n.obs, n.restart, tol = 1e-3){
    for(k in seq_len(n.restart)){ r = run(cur$par); gain = n.obs*(cur$value - r$value)
        if(is.finite(r$value) && r$value < cur$value) cur = r; if(!is.finite(gain) || gain < tol) break }
    cur }

## Brown-Resnick model: Nelder-Mead
nm.run <- function(obj, par, maxit = 1000){ if(!is.finite(obj(par))) return(list(par = par, value = Inf))
    optim(par, obj, method = "Nelder-Mead", control = list(maxit = maxit))[c("par", "value")] }
fit.br <- function(obj, init, n.obs, maxit = 1000, n.restart = 10){ run = function(p) nm.run(obj, p, maxit); restart(run, run(init), n.obs, n.restart) }

## Skewed Brown-Resnick model: BFGS. The starting values of the loading coefficients par[ib] come from start.model (code/R/model.R); as
## start.model does not depend on the sign of b, the likelihood is maximised from b and from -b and the larger maximum is kept.
fit.sbr <- function(obj, obj.start, init, ib, lb, ub, n.obs, seed, b.sd = 0.5, maxit = 1000, n.restart = 5, ncores = 1){
    set.seed(seed); p = init; p[ib] = rnorm(length(ib), 0, b.sd); p = bfgs(obj.start, lb, ub, maxit, ncores)(p)$par
    run = bfgs(obj, lb, ub, maxit, ncores); q = p; q[ib] = -q[ib]; fits = list(run(p), run(q))
    restart(run, fits[[which.min(sapply(fits, `[[`, "value"))]], n.obs, n.restart) }

## BFGS on the real line: parameters with two bounds are transformed by the logit, those with a lower bound by the logarithm. Gradients are
## central differences, over ncores workers. If a step reaches a non-finite point, the best point so far is returned.
bfgs <- function(obj, lb, ub, maxit = 1000, ncores = 1, big = 1e10){ two = is.finite(lb) & is.finite(ub); one = is.finite(lb) & !two
    to.p = function(z){ p = z; p[two] = lb[two] + (ub[two] - lb[two])*plogis(z[two]); p[one] = lb[one] + exp(z[one]); p }
    to.z = function(p){ z = p; z[two] = qlogis((p[two] - lb[two])/(ub[two] - lb[two])); z[one] = log(p[one] - lb[one]); z }
    best = new.env(); fn = function(z){ v = obj(to.p(z)); v = if(is.finite(v)) v else big; if(v < best$v){ best$v = v; best$z = z }; v }
    gr = if(ncores > 1) function(z){ h = 1e-3; i = seq_along(z)
        v = unlist(parallel::mclapply(c(i, -i), function(j){ zz = z; zz[abs(j)] = zz[abs(j)] + sign(j)*h; fn(zz) }, mc.cores = ncores)); (v[i] - v[-i])/(2*h) }
    function(par){ z0 = to.z(par); best$v = Inf; if(fn(z0) >= big) return(list(par = par, value = Inf))
        r = tryCatch(optim(z0, fn, gr, method = "BFGS", control = list(maxit = maxit)), error = function(e) list(par = best$z, value = best$v))
        list(par = to.p(r$par), value = if(r$value >= big) Inf else r$value) } }
