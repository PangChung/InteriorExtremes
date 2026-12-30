## Simulation design, sourced by the scripts of this folder and code/tests/checks.R.
## Model: semivariogram gamma(h) = (|h|/lambda)^vartheta on the 15 x 15 grid; loading xi(s) = 1 + sum_j b_j K_j(s), with K the
## four non-linear functions of a thin-plate regression spline basis of rank 7 (data/sim_inputs.rds; orthogonal, unit sd).
## Fitted parameters: (lambda, vartheta, b1, b2, b3, b4); the mean loading xibar = 1 is fixed.
SI = readRDS("data/sim_inputs.rds"); coord = SI$coord; D = nrow(coord); D0 = as.matrix(dist(coord)); Kb = SI$K.nl; nb = ncol(Kb); xibar0 = 1
iv = 1:2; ib = 2 + seq_len(nb); np = 2 + nb                         # semivariogram and loading parameters
par.names = c("lambda", "vartheta", paste0("b", seq_len(nb)), "xibar")
lb = c(0.01, 0.01, rep(-Inf, nb)); ub = c(Inf, 1.99, rep(Inf, nb)); init = c(7.5, 1, rep(0, nb))
to.par = function(q) c(q, xibar0); to.int = function(p) p[1:np]     # with and without xibar
par2model = function(q) list(Gam = vario.iso(D0, q[1], q[2]), xi = xibar0 + c(Kb %*% q[ib]))
## true values: 12 cases, lambda in {5, 10}, vartheta in {1, 1.5} and three vectors b (cases 1-4: b = 0, Brown-Resnick)
bset = rbind(c(0, 0, 0, 0), c(-0.5, -1, 0.5, 0.5), c(-0.5, 0.5, -0.5, 1))
truths = local({ g = expand.grid(lambda = c(5, 10), vartheta = c(1, 1.5), bcase = 1:3)
    m = cbind(g$lambda, g$vartheta, bset[g$bcase,], xibar0); colnames(m) = par.names; m })
truth.E1 = setNames(c(3, 1, bset[2,], xibar0), par.names)
truth.of = function(exp, case) if(exp == "E1") truth.E1 else truths[case,]
seed.of = function(exp, case, rep, p = 0) 1e7*match(exp, c("E1","E2","E3")) + 1e6*p + 1e4*case + rep
## experiments: E1 max-stable, spectral vs pairwise vs block spectral; E2 max-stable, 12 cases, spectral and block spectral at
## several thresholds u; E3 r_p-Pareto (p = 1, 3), spectral vs score matching
design = list(E1 = list(n = 500, u = 30, u.block = c(20, 30), cases = 1, reps = 300),
              E2 = list(n = 2000, u = c(30, 100), u.block = c(20, 30, 100), u.block5 = c(30, 100), cases = 1:12, reps = 300),
              E3 = list(n = 2000, p = c(1, 3), q = 0.95, cases = 1:12, reps = 300))
pairs.E1 = which(upper.tri(D0) & D0 <= 2 + 1e-8, arr.ind = TRUE)    # pairs of the pairwise likelihood (distance <= 2)
set.seed(1); pairs.theta = t(replicate(60, sort(sample(D, 2))))     # pairs for the error of the extremal coefficients
## blocks: one 3 x 3 (or 5 x 5) window centred at every site; block fits start at lambda = the median within-block distance
blocks.sim = tile.blocks(coord, 3, overlap = TRUE); init.block = init; init.block[1] = block.lag(coord, blocks.sim)
blocks.sim5 = tile.blocks(coord, 5, overlap = TRUE); init.block5 = init; init.block5[1] = block.lag(coord, blocks.sim5)
## quantities whose sandwich standard errors are checked (compare_block.R): the parameters and the mean extremal coefficients at
## distances of about 1.5 and 3
pairs.lag = setNames(lapply(list(c(1.25, 1.75), c(2.75, 3.25)), function(r) which(upper.tri(D0) & D0 > r[1] & D0 <= r[2], arr.ind = TRUE)), c("theta.h1", "theta.h2"))
phi.of = function(q){ M = par2model(q); c(q, sapply(pairs.lag, function(P) mean(theta.pairs(M$Gam, M$xi, P)))) }
