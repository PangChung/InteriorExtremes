## Time one evaluation of the pairwise likelihood of E1 (n = 500, 1,202 pairs) on one core.
source("code/R/utils.R"); src(); source("code/simulation/design.R")
set.seed(1); q = to.int(truth.E1); M0 = par2model(q); Z = simu.maxstable(design$E1$n, make.sampler(M0$Gam, M0$xi))
ob = obj.pairwise(Z, pairs.E1, par2model, lb, ub); t0 = proc.time()[3]; for(i in 1:5) v = ob(q); sec = (proc.time()[3] - t0)/5

logf("pairwise objective: %.3f s per evaluation (value %.4f)", sec, v)
