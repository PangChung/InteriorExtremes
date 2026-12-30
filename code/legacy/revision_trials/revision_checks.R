## Numerical checks of the construction of the skewed Brown-Resnick model.
##   Rscript code/legacy/revision_trials/revision_checks.R
suppressMessages({library(mvtnorm); library(parallel); library(matrixStats)})
source("code/legacy/simulation.R")
source("code/legacy/exponent_functions.R")
orig.pmvnorm <- mvtnorm::pmvnorm
hp <- function(...){a <- list(...); a$algorithm <- Miwa(steps=4096,checkCorr=FALSE); do.call(orig.pmvnorm,a)}
assignInNamespace("pmvnorm",hp,"mvtnorm")
set.seed(12342)
out <- list()
pr <- function(title,x){cat("\n==",title,"==\n"); print(x)}
xi_eta <- function(S,eta) c(S %*% eta)/sqrt(1 + c(eta %*% S %*% eta))
lam = 3; th = 1.2; D = 4
s = cbind(runif(D,1,10),runif(D,1,10))
gam <- function(h) (sqrt(rowSums(h^2))/lam)^th
Gam = (as.matrix(dist(s))/lam)^th
Ka <- function(a){ga = gam(sweep(s,2,a)); outer(ga,ga,"+") - Gam}
x = c(1.3,0.7,2.1,0.9)
eta = c(0.5,-0.3,0.2,-0.4); stopifnot(abs(sum(eta)) < 1e-14)
S0 = Ka(c(0,0)); xi = xi_eta(S0,eta)

## T1. The conditioning-site representation (intensity_skewedHR, V_skewedHR) gives the same value for every i,
##     equal to the closed forms of Theorem 3 and Proposition 1.
T1 = rbind(intensity = c(sapply(1:D,function(i) intensity_skewedHR(x,list(S0,xi),i)), closed=intensity_logskew(x,list(S0,xi),alpha.para=FALSE,log=FALSE)),
           V = c(sapply(1:D,function(i) V_skewedHR(x,list(S0,xi),i)), closed=V_logskew(x,list(S0,xi),alpha.para=FALSE)))
colnames(T1) = c(paste0("i=",1:D),"closed form")
pr("T1: invariance over the conditioning site i",signif(T1,8)); out$T1 = T1

## T2. Fixed xi: the anchor of the scale kernel (or adding a constant to Sigma) does not change the law.
j = 2; Sj = Ka(s[j,]) + 1e-8*diag(D)
T2 = c(anchor.origin = intensity_logskew(x,list(S0,xi),alpha.para=FALSE,log=FALSE),
       anchor.m5.3   = intensity_logskew(x,list(Ka(c(-5,3)),xi),alpha.para=FALSE,log=FALSE),
       Sigma.plus.4  = intensity_logskew(x,list(S0+4,xi),alpha.para=FALSE,log=FALSE),
       anchor.site2.i2 = intensity_skewedHR(x,list(Sj,xi),j))
pr("T2: same xi, different covariance representations of the same semivariogram",signif(T2,8)); out$T2 = T2

## T3. Fixed zero-sum eta: changing the anchor adds a common constant c_a = g_a' eta / sqrt(1 - eta' Gamma eta) to xi.
sden = sqrt(1 - c(eta %*% Gam %*% eta))
T3 = t(sapply(list(c(0,0),c(-5,3),c(20,-10),colMeans(s)),function(a){
    xa = xi_eta(Ka(a),eta); ca = sum(gam(sweep(s,2,a))*eta)/sden
    c(a1=a[1],a2=a[2],c_a=ca,max.err.shift=max(abs(xa - (ca - c(Gam %*% eta)/sden))),
      intensity=intensity_logskew(x,list(Ka(a),xa),alpha.para=FALSE,log=FALSE),
      theta12=V_bi_logskew(c(1,1),list(Ka(a)[1:2,1:2],xa[1:2]),alpha.para=FALSE))
}))
pr("T3: same zero-sum eta, different anchors",signif(T3,7)); out$T3 = T3

## T4. Exact Brown-Resnick subfamily: eta = c Sigma^{-1} 1 gives xi = d 1 and the Brown-Resnick (Huesler-Reiss) law.
q = solve(S0,rep(1,D))
T4 = t(sapply(c(0,0.3,1,-2,10),function(cc){
    e = cc*q; xx = xi_eta(S0,e)
    c(c=cc,d=xx[1],sd.xi=sd(xx),sBR=intensity_logskew(x,list(S0,e),alpha.para=TRUE,log=FALSE),
      HR=intensity_HR(x,list(S0),1),theta12=V_bi_logskew(c(1,1),list(S0[1:2,1:2],xx[1:2]),alpha.para=FALSE),
      theta12.BR=2*pnorm(sqrt(Gam[1,2]/2)))
}))
pr("T4: the ray eta = c Sigma^{-1} 1 (Brown-Resnick for every c)",signif(T4,8)); out$T4 = T4
## and the null space of P = I - 1 q'/(1'q): right null space span{1}, left null space span{q}
P = diag(D) - outer(rep(1,D),q)/sum(q)
pr("T4b: ||P 1||, ||q' P||, ||1' P|| (only the first two vanish)",c(P1=sqrt(sum((P %*% rep(1,D))^2)),qP=sqrt(sum((t(q) %*% P)^2)),oneP=sqrt(sum((t(rep(1,D)) %*% P)^2))))

## T5. eta' 1 = 0 removes the ray (1'q > 0) but is a restriction of the family, not a choice of representative:
##     Sigma = I_2 (gamma_12 = 1), eta(c) = (1,-1) + c 1 gives different laws for different c.
T5 = sapply(c(0,1,3,1000),function(cc) V_bi_logskew(c(1,1),list(diag(2),c(1,-1)+cc),alpha.para=TRUE))
names(T5) = paste0("c=",c(0,1,3,1000))
pr("T5: theta12 along eta(c) = (1,-1) + c 1, Sigma = I2 (BR value 1.520500)",signif(T5,7)); out$T5 = T5

## T6. Projective consistency of the implemented model: marginalising the D-site model (restricting Sigma and xi, which is
##     what fit.model(partial=TRUE) does) agrees with the lower-dimensional exponent function; unit Frechet margins.
big = 1e10
T6 = c(V4.at.x4.inf = V_logskew(c(x[1:3],big),list(S0,xi),alpha.para=FALSE),
       V3.restricted = V_logskew(x[1:3],list(S0[1:3,1:3],xi[1:3]),alpha.para=FALSE),
       V4.margin = V_logskew(c(x[1],big,big,big),list(S0,xi),alpha.para=FALSE), one.over.x1 = 1/x[1])
pr("T6: consistency under marginalisation and unit margins",signif(T6,8)); out$T6 = T6
## ...whereas recomputing a zero-sum slant on the subset (instead of restricting xi) changes the law (AI notes example)
T6b = c(theta.restricted=V_bi_logskew(c(1,1),list(diag(2),xi_eta(diag(4),c(1,-1,1,-1))[1:2]),alpha.para=FALSE),
        theta.rebuilt=V_bi_logskew(c(1,1),list(diag(2),c(1,-1)),alpha.para=TRUE))
pr("T6b: restricting xi vs rebuilding eta on the subset",signif(T6b,7)); out$T6b = T6b

## T7. Bivariate non-exchangeability: V(x,y) != V(y,x) for sBR with xi_1 != xi_2, equality for Brown-Resnick.
xb = c(0.5,-0.3)
T7 = rbind(sBR = c(V_bi_logskew(c(1,2),list(diag(2),xb),alpha.para=FALSE),V_bi_logskew(c(2,1),list(diag(2),xb),alpha.para=FALSE)),
           BR  = c(V_bi_logskew(c(1,2),list(diag(2),c(0,0)),alpha.para=FALSE),V_bi_logskew(c(2,1),list(diag(2),c(0,0)),alpha.para=FALSE)))
colnames(T7) = c("V(1,2)","V(2,1)")
pr("T7: exchangeability check, Sigma = I2",signif(T7,7)); out$T7 = T7

## T8. Long-distance limit with bounded xi: theta12 -> 2 as gamma_12 -> infinity.
T8 = sapply(c(1,4,16,64,256,1024),function(g) V_bi_logskew(c(1,1),list(diag(2)*g,c(0.6,-0.6)),alpha.para=FALSE))
names(T8) = paste0("gamma=",c(1,4,16,64,256,1024))
pr("T8: theta12 for xi = (0.6,-0.6) as gamma_12 grows",signif(T8,6)); out$T8 = T8

## T9. The fixed "step" component and the kernel width used in Figure 2 (d=32) and the simulations (d=15).
T9 = t(sapply(c(32,15),function(d){
    coord = as.matrix(expand.grid(1:d,1:d)); st = rep(0,d^2)
    st[1:floor(d^2/2)] = 0.1; st[(d^2-floor(d^2/2)+1):d^2] = -0.1
    c(d=d,sum=sum(st),plus.max.s2=max(coord[st>0,2]),minus.min.s2=min(coord[st<0,2]),n.zero=sum(st==0),kernel.sd=2*d)
}))
pr("T9: step offset (+0.1 / -0.1 by row of the grid) and Gaussian kernel standard deviation",T9); out$T9 = T9

save(out,file="data/legacy/revision_checks.RData")
cat("\ndone\n")
