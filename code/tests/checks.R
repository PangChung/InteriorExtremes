## Numerical checks of the sBR functions (intensity, extremal coefficients, score matching, simulation).
##   Rscript code/tests/checks.R
source("code/R/utils.R"); src(); source("code/simulation/design.R")
ok = TRUE; chk = function(name, err, tol){ pass = is.finite(err) && err < tol; ok <<- ok && pass
    logf("%-72s %s  (%.2e, tol %.0e)", name, if(pass) "OK  " else "FAIL", err, tol) }
set.seed(42)
tru = truths[7,]; M = par2model(to.int(tru)); G = scale.vario(M$Gam, M$xi)

## 1. bivariate normal cdf against mvtnorm
if(requireNamespace("mvtnorm", quietly = TRUE)){
    h = rnorm(300, sd = 2); k = rnorm(300, sd = 2); r = c(runif(100, -0.3, 0.3), runif(100, -0.75, 0.75), runif(50, -0.92, 0.92), sample(c(-1,1), 50, TRUE)*runif(50, 0.925, 0.999))
    ref = mapply(function(a, b, c) mvtnorm::pmvnorm(upper = c(a, b), corr = matrix(c(1, c, c, 1), 2))[1], h, k, r)
    chk("pbvn vs mvtnorm::pmvnorm (300 random arguments, max abs error)", max(abs(pbvn(h, k, r) - ref)), 1e-7)
}
## 2. the intensity does not depend on the conditioning site
idx = c(1, 17, 100, 140, 225); X = matrix(1/runif(5*length(idx)), 5); sub = function(v) v[idx]
l1 = ll.all(G[idx, idx], M$xi[idx], X); perm = c(3, 1, 2, 4, 5); l3 = ll.all(G[idx[perm], idx[perm]], M$xi[idx[perm]], X[, perm])
chk("intensity: conditioning on site 1 vs site 3 (5 sites)", max(abs(l1 - l3)), 1e-10)
## 3. agreement with the closed-form intensity for a skew-normal scale matrix Sigma + xi xi', for two covariances with semivariogram gamma
if(file.exists("code/legacy/exponent_functions.R")){
    ef = new.env(); sys.source("code/legacy/exponent_functions.R", envir = ef)
    for(a in list(c(0, 0), c(-5, 3))){ ga = (sqrt((coord[idx,1] - a[1])^2 + (coord[idx,2] - a[2])^2)/tru[1])^tru[2]
        Sa = outer(ga, ga, "+") - M$Gam[idx, idx] + outer(M$xi[idx], M$xi[idx])
        ref = ef$intensity_logskew(X, par = list(Sa, M$xi[idx]), alpha.para = FALSE)
        chk(sprintf("intensity vs code/legacy/exponent_functions.R, covariance with origin (%g,%g)", a[1], a[2]), max(abs(ref - l1)), 1e-8) }
}
## 4. bivariate: total mass 2, first moment 1, theta = int max(w,1-w) lambda, -dV/dx1 = F1/x1^2, d2V/dx1dx2 = -lambda
for(pr in list(c(1, 2), c(5, 200), c(30, 31))){ g0 = M$Gam[pr[1], pr[2]]; x1 = M$xi[pr[1]]; x2 = M$xi[pr[2]]; Gp = scale.vario(matrix(c(0, g0, g0, 0), 2), c(x1, x2))
    lam = function(w) exp(ll.all(Gp, c(x1, x2), cbind(w, 1 - w)))
    m0 = integrate(lam, 0, 1, rel.tol = 1e-10)$value; m1 = integrate(function(w) w*lam(w), 0, 1, rel.tol = 1e-10)$value
    th = integrate(function(w) pmax(w, 1 - w)*lam(w), 0, 1, rel.tol = 1e-10)$value
    chk(sprintf("pair (%d,%d): mass 2, mean 1, theta formula", pr[1], pr[2]), max(abs(c(m0 - 2, m1 - 1, th - theta.pair(g0, x1, x2)))), 1e-6)
    V = function(a, b){ gg = g0 + (x1 - x2)^2/2; l1 = pnorm(x1, log.p = TRUE); l2 = pnorm(x2, log.p = TRUE)
        exp(logF.pair(log(b/a) + gg + l2 - l1, g0, x1, x2))/a + exp(logF.pair(log(a/b) + gg + l1 - l2, g0, x2, x1))/b }
    a = 1.3; b = 0.7; e = 1e-4
    chk(sprintf("pair (%d,%d): V(1,1) = theta; V homogeneous of order -1", pr[1], pr[2]), max(abs(c(V(1, 1) - theta.pair(g0, x1, x2), 2*V(2*a, 2*b) - V(a, b)))), 1e-7)
    V12 = (V(a + e, b + e) - V(a + e, b - e) - V(a - e, b + e) + V(a - e, b - e))/(4*e^2)
    V1 = (V(a + e, b) - V(a - e, b))/(2*e); V2 = (V(a, b + e) - V(a, b - e))/(2*e)
    ldens.num = -V(a, b) + log(V1*V2 - V12)
    chk(sprintf("pair (%d,%d): pairwise log density vs finite differences of V", pr[1], pr[2]), abs(ldens.pair(a, b, g0, x1, x2) - ldens.num), 1e-4)
}
## 5. score-matching derivatives against numerical derivatives of the log intensity
x0 = 1/runif(length(idx)) + 1; Gs = G[idx, idx]; xs = M$xi[idx]; f0 = function(x) ll.all(Gs, xs, matrix(x, 1))
d1n = numDeriv::grad(f0, x0); d2n = diag(numDeriv::hessian(f0, x0))
dd = local({ X1 = matrix(x0, 1); n = 1; D = length(idx); o = 2:D; gi = Gs[o,1]; R = chol(outer(gi, gi, "+") - Gs[o,o]); A = chol2inv(R)
    lf = pnorm(xs, log.p = TRUE); v = backsolve(R, xs[o] - xs[1], transpose = TRUE); k = 1 - sum(v^2); al = c(backsolve(R, v))/sqrt(k)
    Z = log(X1[,o,drop=FALSE]) - log(X1[,1]) + rep(gi + lf[o] - lf[1], each = n); s = c(Z %*% al) + xs[1]/sqrt(k)
    z1 = exp(dnorm(s, log = TRUE) - pnorm(s, log.p = TRUE)); z1p = -z1*(s + z1); Gz = -Z %*% A + outer(z1, al); Gu = cbind(-rowSums(Gz), Gz)
    Hu = cbind(-sum(A) + z1p*sum(al)^2, matrix(-diag(A), n, D-1, byrow = TRUE) + outer(z1p, al^2)); Lu = Gu - 1; Lu[,1] = Lu[,1] - 1
    rbind(Lu/X1, (Hu - Lu)/X1^2) })
chk("score matching: analytic gradient / diagonal Hessian of log intensity", max(abs(c(dd[1,] - d1n, (dd[2,] - d2n)/pmax(1, abs(d2n))))), 1e-5)
## 6. limits in the mean loading: xibar -> -Inf gives BR(gamma), xibar -> +Inf gives BR(gamma + Delta^2/2)
L.xi = 1000
Xa = simu.angles(50, make.sampler(M$Gam, M$xi))*D; ll.at = function(c0){ xi = M$xi - tru[["xibar"]] + c0; mean(ll.all(scale.vario(M$Gam, xi), xi, Xa)) }
br.lo = mean(ll.all(M$Gam, rep(0, D), Xa)); br.hi = mean(ll.all(scale.vario(M$Gam, M$xi), rep(0, D), Xa))
chk("mean loading -> -Inf: BR(gamma) (mean log intensity)", abs(ll.at(-L.xi) - br.lo), 2e-3)
chk("mean loading -> +Inf: BR(gamma + Delta^2/2) (mean log intensity)", abs(ll.at(L.xi) - br.hi), 1e-6)
lev = c(-1000, -400, -100, -40, -10, 10, 40)
logf("   distance of the mean log intensity to its limit (case 7): %s", paste(sprintf("%g: %.1e", lev, abs(sapply(lev, ll.at) - ifelse(lev < 0, br.lo, br.hi))), collapse = ", "))
## 7. sampler: margins D E[w_i] = 1 and D E[max(w_i, w_j)] = theta_ij (angles); max-stable -log P(Z_i <= 1, Z_j <= 1) = theta_ij
Ss = make.sampler(M$Gam[idx, idx], M$xi[idx]); W = simu.angles(4e4, Ss); th = sapply(list(c(1,2), c(2,3), c(4,5)), function(q) theta.pair(M$Gam[idx[q[1]], idx[q[2]]], M$xi[idx[q[1]]], M$xi[idx[q[2]]]))
the = sapply(list(c(1,2), c(2,3), c(4,5)), function(q) length(idx)*mean(pmax(W[,q[1]], W[,q[2]])))
chk("sampler (angles, 4e4): D E[w_i] = 1", max(abs(length(idx)*colMeans(W) - 1)), 0.03)
chk("sampler (angles, 4e4): D E[max(w_i, w_j)] = theta_ij", max(abs(the - th)), 0.03)
Zm = simu.maxstable(2e4, Ss); thm = sapply(list(c(1,2), c(2,3), c(4,5)), function(q) -log(mean(Zm[,q[1]] <= 1 & Zm[,q[2]] <= 1)))
chk("sampler (max-stable, 2e4): -log P(Z_i <= 1, Z_j <= 1) = theta_ij", max(abs(thm - th)), 0.04)
chk("sampler (max-stable, 2e4): unit Frechet margins, P(Z_i <= 1) = exp(-1)", max(abs(colMeans(Zm <= 1) - exp(-1))), 0.012)
Rp = simu.rpareto(2000, Ss, 3); chk(sprintf("r_3-Pareto: r_3(X) >= 1 and r_3 unit Pareto (acceptance %.2f)", Rp$acc), abs(mean(1/r.p(Rp$X, 3) <= 0.5) - 0.5) + any(r.p(Rp$X, 3) < 1), 0.04)
## 8. design
chk("E1 uses 1,202 pairs", abs(nrow(pairs.E1) - 1202), 0.5)
logf(if(ok) "ALL CHECKS PASSED" else "SOME CHECKS FAILED")
