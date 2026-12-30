## Extremal coefficients of the fits of revision_florida_freelevel.R, with a formula that is stable for very negative loadings.
rm(list=ls())
suppressMessages({library(mvtnorm)})
load("data/legacy/application_florida_5km_missing_spectral.RData")   # res.spectral, loc, basis, ...
load("data/legacy/revision_florida_freelevel.RData")                 # res
D = nrow(loc)
Vmat <- function(par) matrix(c(cos(par[3]),par[4]*sin(par[3]),-sin(par[3]),par[4]*cos(par[3])),2,2)
Gam.fun <- function(par) (as.matrix(dist(loc %*% t(Vmat(par))))/par[1])^par[2]
xi.parts <- function(par){
    G = Gam.fun(par); eta = c(basis %*% par[5:8]); s2 = 1 - c(eta %*% G %*% eta)
    list(G=G,eta=eta,s=sqrt(s2),xi0=-c(G %*% eta)/sqrt(s2))
}
cond.term <- function(g,xk,xo){   # E[ Phi((l_o - l_k + g - (xk - xo) U)/sqrt(2 g - (xk-xo)^2)) | U < xk ]
    lk = pnorm(xk,log.p=TRUE); lo = pnorm(xo,log.p=TRUE); dd = xk - xo; s = sqrt(2*g - dd^2)
    f = function(p) pnorm((lo - lk + g - dd*qnorm(log(p) + lk,log.p=TRUE))/s)
    integrate(f,0,1,rel.tol=1e-10,subdivisions=500L)$value
}
theta.pair.stable <- function(g,xi) cond.term(g,xi[1],xi[2]) + cond.term(g,xi[2],xi[1])
theta.pair.old <- function(g,xi){
    lf = pnorm(xi,log.p=TRUE); val = 0
    for(k in 1:2){i = k; j = 3-k; S = matrix(c(2*g,xi[i]-xi[j],xi[i]-xi[j],1),2)
        val = val + pmvnorm(upper=c(lf[j]-lf[i]+g,xi[i]),sigma=S,algorithm=Miwa(steps=512))[[1]]/exp(lf[i])}
    val
}

## checks: agreement with the old formula at moderate levels; Brown-Resnick limits at extreme levels
set.seed(1); g = 0.8; xi2 = c(0.3,-0.4)
cat(sprintf("check moderate level: stable %.8f old %.8f\n",theta.pair.stable(g,xi2),theta.pair.old(g,xi2)))
for(cc in c(-200,-30,-15,0,15,200)) cat(sprintf("check level %5.0f: stable %.6f | BR(gamma) %.6f | BR(gamma_C) %.6f | old %.6f\n",cc,
    theta.pair.stable(g,xi2+cc),2*pnorm(sqrt(g/2)),2*pnorm(sqrt((g-diff(xi2)^2/2)/2)),tryCatch(theta.pair.old(g,xi2+cc),error=function(e) NA)))

idx.ref = res[[1]]$theta$idx.ref; emp = res[[1]]$theta$emp
theta.map <- function(par8,cc){
    q = xi.parts(par8); xi = q$xi0 + cc
    sapply(idx.ref,function(j) sapply(1:D,function(i) if(i==j) 1 else theta.pair.stable(q$G[i,j],xi[c(i,j)])))
}
theta.map.lim <- function(par8){   # level -> -infinity: Brown-Resnick with gamma_C
    q = xi.parts(par8); GC = q$G - 0.5*outer(q$xi0,q$xi0,"-")^2
    sapply(idx.ref,function(j) 2*pnorm(sqrt(GC[,j]/2)))
}
br.map <- function(par4) {G = Gam.fun(c(par4,0,0,0,0)); sapply(idx.ref,function(j) 2*pnorm(sqrt(G[,j]/2)))}
mae = function(m) mean(abs(m-emp)[-idx.ref,])
theta.res = list()
for(nm in names(res)){
    r = res[[nm]]; t0 = proc.time()[3]
    m.anch = theta.map(r$par.hat,r$c.med)
    m.free = theta.map(r$f.free$par[1:8],r$f.free$par[9])
    m.lim  = theta.map.lim(r$f.free$par[1:8])
    m.br   = br.map(res.spectral[[nm]]$br$par[1:4])
    cat(sprintf("[%s] level %.2f | range theta: anchored [%.3f,%.3f] free [%.3f,%.3f] | mean|theta - emp|: BR %.4f, anchored %.4f, free %.4f, free-limit %.4f | max|free - limit| %.2e, max|free - anchored| %.4f | %.1f min\n",
        nm, r$f.free$par[9], min(m.anch), max(m.anch), min(m.free), max(m.free), mae(m.br), mae(m.anch), mae(m.free), mae(m.lim),
        max(abs(m.free-m.lim)), max(abs(m.free-m.anch)), (proc.time()[3]-t0)/60))
    theta.res[[nm]] = list(anchored=m.anch,free=m.free,free.limit=m.lim,br=m.br,emp=emp,idx.ref=idx.ref)
}
save(theta.res,file="data/legacy/revision_florida_theta.RData")
cat("done\n")
