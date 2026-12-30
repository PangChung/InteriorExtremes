## Trial: Red Sea fits (9 annual maxima with mean > 10): Brown-Resnick, skewed Brown-Resnick with a fixed and with a free mean
## loading; delete-one jackknife.

rm(list=ls())
ncores = 3; stage = "all"
args <- commandArgs(TRUE); for (arg in args) eval(parse(text = arg))
library(parallel); library(mvtnorm)
source("code/legacy/simulation.R")
source("code/legacy/exponent_functions.R")
set.seed(20261205)
out.file = "data/legacy/revision_redsea_freelevel.RData"
ckpt.file = "data/legacy/revision_redsea_freelevel_ckpt.RData"
logf <- function(...) {cat(sprintf(...),"\n"); flush.console()}

### data and basis (as code/legacy/application.R) ###
load("data/raw/data_application.RData") # distmat, loc.sub, loc.sub.trans, maxima.frechet
loc = loc.sub.trans; D = nrow(loc)
u = 10
idx.ev = which(rowMeans(maxima.frechet) > u); n = length(idx.ev)
X = maxima.frechet[idx.ev,,drop=FALSE]/u
idx.centers = unlist(lapply(quantile(loc[,1],seq(0.1,0.9,length.out=5)),function(x){ idx = abs(loc[,1] - x) < 5; which(idx)[which.min(abs(loc[idx,2] - median(loc[idx,2])))]}))
basis <- sapply(idx.centers,function(x){y=dnorm(distmat[x,],mean=0,sd=ncol(distmat)*2);y=y-mean(y);y/sqrt(sum(y^2))})
stopifnot(max(abs(colSums(basis))) < 1e-10)
nb = ncol(basis)
logf("Red Sea: D=%d sites, n=%d events with mean > %g (years %s); anchor = origin, min distance to the sites %.0f km",
     D,n,u,paste(idx.ev,collapse=","),min(sqrt(rowSums(loc^2))))

### anchor-free quantities (anisotropic semivariogram of vario.func2) ###
Vmat <- function(par) matrix(c(cos(par[3]),par[4]*sin(par[3]),-sin(par[3]),par[4]*cos(par[3])),2,2)
Gam.fun <- function(par) (as.matrix(dist(loc %*% t(Vmat(par))))/par[1])^par[2]
g.fun <- function(par,a) (sqrt(rowSums((sweep(loc,2,a) %*% t(Vmat(par)))^2))/par[1])^par[2]
xi.parts <- function(par,G=Gam.fun(par)){
    eta = c(basis %*% par[4+1:nb]); s2 = 1 - c(eta %*% G %*% eta)
    list(G=G,eta=eta,s=sqrt(s2),xi0=-c(G %*% eta)/sqrt(s2))
}
c.anchor <- function(par,a=c(0,0),xp=xi.parts(par)) sum(g.fun(par,a)*xp$eta)/xp$s

### log-intensity of each event (all sites observed), conditioning on site 1; uses gamma and xi only ###
ll.all <- function(G,xi,X){
    m = nrow(X); i = 1; o = 2:D
    gi = G[o,i]; Gi = outer(gi,gi,"+") - G[o,o]
    R = tryCatch(chol(Gi),error=function(e) NULL); if(is.null(R)) return(rep(-Inf,m))
    lf = pnorm(xi,log.p=TRUE)
    a = gi + lf[o] - lf[i]
    Zc = log(X[,o,drop=FALSE]) - log(X[,i]) + rep(a,each=m)
    W = backsolve(R,t(Zc),transpose=TRUE)
    v = backsolve(R,xi[o]-xi[i],transpose=TRUE)
    k = 1 - sum(v^2); if(k <= 0) return(rep(-Inf,m))
    al = backsolve(R,v)/sqrt(k); al0 = xi[i]/sqrt(k)
    -0.5*colSums(W^2) - sum(log(diag(R))) - (D-1)/2*log(2*pi) +
        pnorm(c(Zc %*% al) + al0,log.p=TRUE) - lf[i] - rowSums(log(X)) - log(X[,i])
}

### parameters: (lambda, vartheta, zeta, m) | b_1..b_5 | level ###
## zeta is allowed in [-pi/2, pi/2]: (lambda, zeta, m) and (lambda/m, zeta -+ pi/2, 1/m) give the same semivariogram,
## and the paper's bound pi/4 was active, so the wider interval avoids an artificial boundary.
lb4 = c(0.01,0.01,-pi/2,0.01); ub4 = c(Inf,1.99,pi/2,Inf); c.lim = 60
canon <- function(p4){ if(abs(p4[3]) > pi/4){ p4 = c(p4[1]/p4[4], p4[3]-sign(p4[3])*pi/2, p4[2], 1/p4[4])[c(1,3,2,4)] }; p4 }
nll.br   <- function(p,Xd=X){ if(any(p < lb4 | p > ub4)) return(Inf); -mean(ll.all(Gam.fun(p),rep(0,D),Xd)) }
nll.anch <- function(p,Xd=X){ if(any(p[1:4] < lb4 | p[1:4] > ub4)) return(Inf); q = xi.parts(p); if(!is.finite(q$s)) return(Inf)
                              -mean(ll.all(q$G,q$xi0 + c.anchor(p,xp=q),Xd)) }
nll.free <- function(p,Xd=X){ if(any(p[1:4] < lb4 | p[1:4] > ub4) | abs(p[5+nb]) > c.lim) return(Inf); q = xi.parts(p[1:(4+nb)])
                              if(!is.finite(q$s)) return(Inf); -mean(ll.all(q$G,q$xi0 + p[5+nb],Xd)) }
## optimiser with progress log and checkpoint of the best point
fit <- function(fn,init,lower,upper,tag,Xd=X,maxit=3000,verbose=TRUE){
    best = list(value=Inf,par=init); cnt = 0; t0 = proc.time()[3]
    f = function(p){ v = fn(p,Xd); cnt <<- cnt + 1
        if(is.finite(v) && v < best$value){ best$value <<- v; best$par <<- p }
        if(verbose && cnt %% 250 == 0){ logf("  [%s] %d evals, %.1f min, best nll %.6f, par %s",tag,cnt,(proc.time()[3]-t0)/60,best$value,paste(signif(best$par,4),collapse=","))
            save(best,tag,file=ckpt.file) }
        if(is.finite(v)) v else 1e10 }
    r = optim(init,f,method="L-BFGS-B",lower=lower,upper=upper,control=list(maxit=maxit,parscale=c(50,rep(1,length(init)-1))))
    r$evals = cnt; r$minutes = (proc.time()[3]-t0)/60
    if(best$value < r$value){ r$par = best$par; r$value = best$value }
    r
}

### (A) checks against fit.model and the published Table 3 values ###
p.br.tab = c(64.78,1.16,0.79,1.14); p.sbr.tab = c(51.36,1.33,0.79,1.12,-13.49,-8.31,2.05,12.85,15.07)
vf2 = function(l,p,nc=NULL) vario.func2(l,p)
xp = xi.parts(p.sbr.tab); Sig = vf2(loc,p.sbr.tab[1:4])
xi.a = c(Sig %*% xp$eta)/sqrt(c(1 + xp$eta %*% Sig %*% xp$eta))
err.shift = max(abs(xi.a - (xp$xi0 + c.anchor(p.sbr.tab,xp=xp))))
dat.raw = apply(maxima.frechet[idx.ev[1:2],,drop=FALSE],1,function(x) list(which(x>0),x[x>0]))
t0 = proc.time()[3]
v.fm = sapply(1:2,function(j) -fit.model(data=dat.raw[j],loc=loc,init=p.sbr.tab,model="logskew",FUN=vf2,basis=basis,alpha.func=alpha.func,
                                         idx.para=1:4,partial=TRUE,opt=FALSE)$value)
t.fm = proc.time()[3]-t0
t0 = proc.time()[3]; v.my = ll.all(xp$G,xi.a,maxima.frechet[idx.ev[1:2],,drop=FALSE]); t.my = proc.time()[3]-t0
logf("[check] anchored shift identity error %.2e; |ll - ll_fit.model| = %.2e (%s vs %s); time per 2 events: fit.model %.1fs, here %.2fs",
     err.shift,max(abs(v.my-v.fm)),paste(round(v.my,3),collapse=","),paste(round(v.fm,3),collapse=","),t.fm,t.my)
## which data set gives the published Table 3 objective (16782.41 BR, 16445.17 sBR)?
X3 = maxima.frechet[order(-rowSums(maxima.frechet))[1:3],,drop=FALSE]
for(nm in c("top3","top9")){
    Xd = if(nm=="top3") X3 else maxima.frechet[idx.ev,,drop=FALSE]
    logf("[check] %s (unscaled data): sum nll at Table 3 BR = %.2f, at Table 3 sBR (anchored) = %.2f; level c_a = %.3f",
         nm,-sum(ll.all(Gam.fun(p.br.tab),rep(0,D),Xd)),-sum(ll.all(xp$G,xi.a,Xd)),c.anchor(p.sbr.tab,xp=xp))
}
logf("[check] Table 3 sBR in anchor-free form: level %.3f, shape f range [%.2f, %.2f], 1 - eta'Gamma eta = %.3g",
     c.anchor(p.sbr.tab,xp=xp),min(xp$xi0),max(xp$xi0),xp$s^2)
if(stage=="check") quit(save="no")

### (B) fits ###
res = list(idx.ev=idx.ev,u=u,basis=basis,idx.centers=idx.centers)
r.br = fit(nll.br,c(64.78,1.16,0.7,1.14),lb4,ub4,"BR"); res$br = r.br; save(res,file=out.file)
logf("[BR] nll %.6f, par %s (canonical %s), %d evals, %.1f min, conv %d",r.br$value,paste(round(r.br$par,4),collapse=","),
     paste(round(canon(r.br$par),4),collapse=","),r.br$evals,r.br$minutes,r.br$convergence)

lbA = c(lb4,rep(-Inf,nb)); ubA = c(ub4,rep(Inf,nb))
starts = list(c(r.br$par,rep(0.1,nb)*c(1,-1,1,-1,1)), p.sbr.tab*c(1,1,0,1,rep(1,nb)) + c(0,0,min(r.br$par[3],pi/2-0.01),0,rep(0,nb)))
r.anch = NULL
for(k in seq_along(starts)){ r = fit(nll.anch,starts[[k]],lbA,ubA,sprintf("sBR.anch start %d",k))
    logf("[sBR.anch start %d] nll %.6f, par %s, level c_a %.3f, %d evals, %.1f min, conv %d",k,r$value,paste(round(r$par,4),collapse=","),
         c.anchor(r$par),r$evals,r$minutes,r$convergence)
    if(is.null(r.anch) || r$value < r.anch$value) r.anch = r }
res$anch = r.anch; res$anch$level = c.anchor(r.anch$par); save(res,file=out.file)

## profile of the level at the anchored estimates, to choose the start of the free fit
q = xi.parts(r.anch$par); c.seq = sort(c(seq(-40,40,by=2),res$anch$level))
prof = sapply(c.seq,function(cc) -mean(ll.all(q$G,q$xi0+cc,X)))
logf("[profile] at anchored estimates: nll at level c_a=%.3f: %.6f; min %.6f at level %.1f; at -40: %.6f, at +40: %.6f",
     res$anch$level,prof[c.seq==res$anch$level][1],min(prof),c.seq[which.min(prof)],prof[1],prof[length(prof)])
res$prof = list(c.seq=c.seq,prof=prof)
lbF = c(lbA,-c.lim); ubF = c(ubA,c.lim)
starts = list(c(r.anch$par,res$anch$level), c(r.anch$par,c.seq[which.min(prof)]))
r.free = NULL
for(k in seq_along(starts)){ r = fit(nll.free,starts[[k]],lbF,ubF,sprintf("sBR.free start %d",k))
    logf("[sBR.free start %d] nll %.6f, par %s, %d evals, %.1f min, conv %d",k,r$value,paste(round(r$par,4),collapse=","),r$evals,r$minutes,r$convergence)
    if(is.null(r.free) || r$value < r.free$value) r.free = r }
q = xi.parts(r.free$par[1:(4+nb)])
r.free$lim = c(minus=-mean(ll.all(q$G - 0.5*outer(q$xi0,q$xi0,"-")^2,rep(0,D),X)), plus=-mean(ll.all(q$G,rep(0,D),X)))
res$free = r.free; save(res,file=out.file)
aic = c(BR=2*n*r.br$value+2*4, sBR.anch=2*n*r.anch$value+2*(4+nb), sBR.free=2*n*r.free$value+2*(5+nb))
res$aic = aic; save(res,file=out.file)
logf("[sBR.free] best nll %.6f (anchored %.6f, BR %.6f); level %.3f; limits at fitted (gamma,eta): level->-inf %.6f, level->+inf %.6f",
     r.free$value,r.anch$value,r.br$value,r.free$par[5+nb],r.free$lim["minus"],r.free$lim["plus"])
logf("[AIC] %s ; logL gains: sBR.anch-BR %.2f, sBR.free-BR %.2f, sBR.free-sBR.anch %.2f",paste(sprintf("%s=%.2f",names(aic),aic),collapse=" "),
     n*(r.br$value-r.anch$value),n*(r.br$value-r.free$value),n*(r.anch$value-r.free$value))

### (C) delete-one jackknife over the 9 events (warm starts at the full-data estimates) ###
jk <- function(fn,par,lower,upper,tag){
    est = mclapply(1:n,function(j){ r = fit(fn,par,lower,upper,paste(tag,j),Xd=X[-j,,drop=FALSE],verbose=FALSE); c(r$par,r$value,r$convergence) },mc.cores=ncores)
    est = do.call(rbind,est); th = est[,seq_along(par),drop=FALSE]
    list(est=est,se=sqrt((n-1)/n*colSums(sweep(th,2,colMeans(th))^2)))
}
t0 = proc.time()[3]; res$jk.br = jk(nll.br,r.br$par,lb4,ub4,"jk BR"); save(res,file=out.file)
logf("[jackknife BR] SE %s ; %.1f min",paste(round(res$jk.br$se,4),collapse=","),(proc.time()[3]-t0)/60)
t0 = proc.time()[3]; res$jk.free = jk(nll.free,r.free$par,lbF,ubF,"jk sBR.free"); save(res,file=out.file)
logf("[jackknife sBR.free] SE %s ; levels %s ; %.1f min",paste(round(res$jk.free$se,4),collapse=","),
     paste(round(res$jk.free$est[,5+nb],2),collapse=","),(proc.time()[3]-t0)/60)
logf("done")
