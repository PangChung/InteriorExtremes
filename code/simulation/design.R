## Simulation design (Section 5 and Supplement G.1), sourced by the scripts of this folder and code/tests/checks.R.
## Model: semivariogram gamma(h) = (|h|/lambda)^vartheta on the 15 x 15 grid; loading xi(s) = 1 + sum_j b_j K_j(s), with K the
## four non-linear functions of a thin-plate regression spline basis of rank 7 (data/sim_inputs.rds; orthogonal, unit sd).
## Parameters: (lambda, vartheta, b1, b2, b3, b4).
SI = readRDS("data/sim_inputs.rds"); coord = SI$coord; K = SI$basis; D = nrow(coord); D0 = as.matrix(dist(coord)); ib = 3:6
par.names = c("lambda", "vartheta", paste0("b", 1:4))
lb = c(0.01, 0.01, rep(-Inf, 4)); ub = c(Inf, 1.99, rep(Inf, 4)); init = c(7.5, 1, rep(0, 4))
par2model = function(q) list(Gam = vario.iso(D0, q[1], q[2]), xi = 1 + c(K %*% q[ib]))
## true values: E1, and the 12 cases of E2 and E3 (cases 1-4: b = 0, Brown-Resnick)
bset = rbind(c(0, 0, 0, 0), c(-0.5, -1, 0.5, 0.5), c(-0.5, 0.5, -0.5, 1))
truths = local({ g = expand.grid(lambda = c(5, 10), vartheta = c(1, 1.5), bcase = 1:3); m = cbind(g$lambda, g$vartheta, bset[g$bcase,]); colnames(m) = par.names; m })
truth.of = function(exp, case) if(exp == "E1") setNames(c(3, 1, bset[2,]), par.names) else truths[case,]
seed.of = function(exp, case, rep, p = 0) 1e7*match(exp, c("E1","E2","E3")) + 1e6*p + 1e4*case + rep
## E1: max-stable data, spectral, pairwise and block spectral (3 x 3) likelihoods
## E2: max-stable data, spectral and block spectral likelihoods with thresholds u = 30 and 100, and 5 x 5 blocks with u = 30
## E3: r_p-Pareto data (p = 1, 3), spectral likelihood and score matching for the 5% largest events
design = list(E1 = list(n = 500, u = 30, u.block = 30, cases = 1, reps = 300),
              E2 = list(n = 2000, u = c(30, 100), u.block = c(30, 100), u.block5 = 30, cases = 1:12, reps = 300),
              E3 = list(n = 2000, p = c(1, 3), q = 0.95, cases = 1:12, reps = 300))
pairs.E1 = which(upper.tri(D0) & D0 <= 2 + 1e-8, arr.ind = TRUE)    # 1,202 pairs of the pairwise likelihood
set.seed(1); pairs.theta = t(replicate(60, sort(sample(D, 2))))     # pairs for the error of the extremal coefficients
## blocks: windows centred at every site; the starting value of lambda is the median distance within the blocks
blocks3 = tile.blocks(coord, 3); init3 = init; init3[1] = block.lag(coord, blocks3)
blocks5 = tile.blocks(coord, 5); init5 = init; init5[1] = block.lag(coord, blocks5)
