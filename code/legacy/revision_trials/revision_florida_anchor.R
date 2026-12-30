## Trial: sensitivity of the Florida fits to the origin of the covariance function. With a different origin, the loading changes by a
## constant only. The script verifies this, profiles the likelihood in the constant and refits the model with another origin and with
## a free constant.

rm(list=ls())
ncores = 12
args <- commandArgs(TRUE); for (arg in args) eval(parse(text = arg))
library(parallel); library(mvtnorm); library(matrixStats)
source("code/legacy/simulation.R")
source("code/legacy/exponent_functions.R")
set.seed(20261204)
out.file = "data/legacy/revision_florida_anchor.RData"
logf <- function(...) {cat(sprintf(...),"\n"); flush.console()}

### data preparation: identical to code/legacy/application_florida_5km_missing.R ###
load("data/legacy/florida_agg/hourly_b3.RData")
pwm.gpd <- function(y){
    y <- sort(y); n <- length(y); p <- (seq_len(n)-0.35)/n
    a0 <- mean(y); a1 <- mean((1-p)*y)
    c(2-a0/(a0-2*a1), 2*a0*a1/(a0-2*a1))
}
to.pareto <- function(y){
    n <- length(y); Fe <- rank(y,ties.method="average")/(n+1)
    thr <- quantile(y[y>0],0.95,names=FALSE); ex <- y>thr
    if(sum(ex)>=30){
        pr <- pwm.gpd(y[ex]-thr)
        z <- pmax(1+pr[1]*(y[ex]-thr)/pr[2],1e-300)
        Fe[ex] <- 1-pmax(mean(ex)*z^(-1/pr[1]),0.1/(n+1))
    }
    1/(1-Fe)
}
wet <- Y > 0
Z <- apply(Y,2,to.pareto); Z[!wet] <- 0
rm(Y); invisible(gc())
D <- ncol(Z)
load("data/legacy/application_florida_5km_missing_spectral.RData") # res.spectral, sets, loc, basis, basis.centers
stopifnot(max(abs(colSums(basis))) < 1e-12)
lb = c(0.01,0.01,-pi/4,0.01,rep(-Inf,4)); ub = c(Inf,1.99,pi/4,Inf,rep(Inf,4))
vario_fast <- function(loc,par,ncores=NULL){
    lambda = par[1];alpha = par[2];theta = par[3];a = par[4]
    V = matrix(c(cos(theta),a*sin(theta),-sin(theta),a*cos(theta)),2,2)
    L = loc %*% t(V); g0 = (sqrt(rowSums(L^2))/lambda)^alpha
    outer(g0,g0,"+") - (as.matrix(dist(L))/lambda)^alpha
}
wet.list <- function(X,Wm) lapply(seq_len(nrow(X)),function(i){U = which(Wm[i,]); list(U,X[i,U])})
logf("min distance of a grid cell to the anchor (median origin): %.4f (grid spacing ~0.1)", min(sqrt(rowSums(loc^2))))

### anchor-free quantities ###
Vmat <- function(par) matrix(c(cos(par[3]),par[4]*sin(par[3]),-sin(par[3]),par[4]*cos(par[3])),2,2)
Gam.fun <- function(par) (as.matrix(dist(loc %*% t(Vmat(par))))/par[1])^par[2]
g.fun <- function(par,a) (sqrt(rowSums((sweep(loc,2,a) %*% t(Vmat(par)))^2))/par[1])^par[2]
xi.parts <- function(par){
    G = Gam.fun(par); eta = c(basis %*% par[5:8]); s2 = 1 - c(eta %*% G %*% eta)
    list(G=G,eta=eta,s=sqrt(s2),xi0=-c(G %*% eta)/sqrt(s2))
}
c.anchor <- function(par,a,xp=xi.parts(par)) sum(g.fun(par,a)*xp$eta)/xp$s

### log-intensity per event from gamma and xi only (conditioning on the first wet site) ###
ll.event <- function(U,x,G,xi,lf){
    n = length(x)
    if(n==1) return(-2*log(x))
    i = U[1]; o = U[-1]
    gi = G[o,i]
    Gi = outer(gi,gi,"+") - G[o,o,drop=FALSE]          # Cov(L_j - L_i), j in o
    R = chol(Gi)
    a = gi + lf[o] - lf[i]                             # a_j - a_i
    z = log(x[-1]) - log(x[1]) + a                     # centred log-ratios
    w = backsolve(R,z,transpose=TRUE)
    dl = xi[o] - xi[i]
    v = backsolve(R,dl,transpose=TRUE)
    k = 1 - sum(v^2); if(k <= 0) return(-Inf)          # admissibility of the increment law
    Gidl = backsolve(R,v)                              # Gi^{-1} dl
    al = Gidl/sqrt(k)
    al0 = xi[i]/sqrt(k)                                # tau * sqrt(1 + al' Gi al) = tau / sqrt(k)
    -0.5*sum(w^2) - sum(log(diag(R))) - (n-1)/2*log(2*pi) +
        pnorm(sum(al*z) + al0,log.p=TRUE) - pnorm(xi[i],log.p=TRUE) - sum(log(x)) - log(x[1])
}
make.ll <- function(dat,nc=ncores){
    chunks = split(seq_along(dat),rep(seq_len(nc),length.out=length(dat)))
    function(G,xi){
        lf = pnorm(xi,log.p=TRUE)
        v = mclapply(chunks,function(ix) sapply(ix,function(j) ll.event(dat[[j]][[1]],dat[[j]][[2]],G,xi,lf)),mc.cores=nc)
        out = numeric(length(dat)); for(k in seq_along(chunks)) out[chunks[[k]]] = v[[k]]
        out
    }
}

res <- list()
for(nm in c("p=10,q=0.95","p=1,q=0.95","p=Inf,q=0.95")){
    s = sets[[nm]]; X = Z[s$idx,,drop=FALSE]/s$u; Wm = wet[s$idx,,drop=FALSE]
    dat = wet.list(X,Wm); ll = make.ll(dat); n = length(dat)
    par.hat = res.spectral[[nm]]$sbr$par; br = res.spectral[[nm]]$br
    xp = xi.parts(par.hat)
    ## (A) common-shift identity and check of the likelihood implementation
    Sig = vario_fast(loc,par.hat[1:4])
    xi.med = c(Sig %*% xp$eta)/sqrt(c(1 + xp$eta %*% Sig %*% xp$eta))
    c.med = c.anchor(par.hat,c(0,0),xp)
    err.shift = max(abs(xi.med - (xp$xi0 + c.med)))
    t0 = proc.time()[3]; nll.hat = -mean(ll(xp$G,xi.med)); t.eval = proc.time()[3]-t0
    i.chk = seq_len(min(n,40))
    v.fm = sapply(i.chk,function(j) -fit.model(data=dat[j],loc=loc,init=par.hat,model="logskew",FUN=function(l,p,nc=NULL) vario_fast(l,p),
        basis=basis,alpha.func=alpha.func,idx.para=1:4,partial=TRUE,opt=FALSE)$value)
    err.ll = max(abs(v.fm - ll(xp$G,xi.med)[i.chk]))
    logf("[%s] n=%d | max|xi_med - (xi0 + c_med)| = %.2e | max|ll_inc - ll_fit.model| = %.2e | nll %.6f (saved %.6f) | %.1fs/eval",
         nm,n,err.shift,err.ll,nll.hat,res.spectral[[nm]]$sbr$value,t.eval)
    ## anchors: every grid cell, the corners and centre of the bounding box
    rx = range(loc[,1]); ry = range(loc[,2])
    corners = rbind(SW=c(rx[1],ry[1]),SE=c(rx[2],ry[1]),NW=c(rx[1],ry[2]),NE=c(rx[2],ry[2]),centre=c(mean(rx),mean(ry)))
    c.grid = sapply(1:D,function(i) c.anchor(par.hat,loc[i,],xp))
    c.corn = apply(corners,1,function(a) c.anchor(par.hat,a,xp))
    logf("[%s] c at median anchor %.4f; over grid-cell anchors [%.4f, %.4f]; corners %s",nm,c.med,min(c.grid),max(c.grid),
         paste(sprintf("%s=%.4f",names(c.corn),c.corn),collapse=" "))
    r = list(n=n,par.hat=par.hat,c.med=c.med,c.grid=c.grid,c.corn=c.corn,corners=corners,err.shift=err.shift,err.ll=err.ll,
             nll.hat=nll.hat,xi0=xp$xi0,t.eval=t.eval)
    if(nm=="p=Inf,q=0.95"){res[[nm]] = r; next} # slant not identified for p=Inf: no profiles/refits
    ## (B) profile of the log-likelihood in c at the fitted (lambda, theta, zeta, m, b)
    rng = range(c(c.grid,c.corn)); w = diff(rng)
    c.seq = sort(unique(c(seq(rng[1]-w,rng[2]+w,length.out=25),c.med)))
    prof = sapply(c.seq,function(cc) -n*mean(ll(xp$G,xp$xi0+cc)))
    opt.c = optimize(function(cc) -mean(ll(xp$G,xp$xi0+cc)),interval=c(rng[1]-3*w-1,rng[2]+3*w+1),tol=1e-6)
    logf("[%s] profile: total loglik range over anchor c's = %.3f; c-hat (others fixed) = %.4f, gain = %.3f",
         nm, diff(range(-prof[c.seq>=rng[1] & c.seq<=rng[2]])), opt.c$minimum, n*(nll.hat-opt.c$objective))
    r$c.seq = c.seq; r$prof = prof; r$opt.c = opt.c
    ## (C) refits: SW-corner anchor, and anchor-free model with free common level c
    obj.corner <- function(p){
        p2 = par.hat; p2[] = p
        if(any(p2 < lb | p2 > ub)) return(Inf)
        q = xi.parts(p2); -mean(ll(q$G,q$xi0 + c.anchor(p2,corners["SW",],q)))
    }
    obj.free <- function(p){
        p2 = p[1:8]
        if(any(p2 < lb | p2 > ub)) return(Inf)
        q = xi.parts(p2); -mean(ll(q$G,q$xi0 + p[9]))
    }
    t0 = proc.time()[3]
    f.corner = optim(par.hat,obj.corner,method="L-BFGS-B",lower=lb,upper=ub,control=list(maxit=500))
    logf("[%s] SW-corner refit: nll %.6f (median-anchor %.6f), par %s, %.1f min",nm,f.corner$value,nll.hat,
         paste(round(f.corner$par,4),collapse=","),(proc.time()[3]-t0)/60)
    t0 = proc.time()[3]
    f.free = optim(c(par.hat,c.med),obj.free,method="L-BFGS-B",lower=c(lb,-Inf),upper=c(ub,Inf),control=list(maxit=500))
    logf("[%s] free-c refit: nll %.6f, par %s, %.1f min",nm,f.free$value,paste(round(f.free$par,4),collapse=","),(proc.time()[3]-t0)/60)
    aic = c(BR=2*n*br$value+2*4, sBR.median=2*n*nll.hat+2*8, sBR.corner=2*n*f.corner$value+2*8, sBR.freec=2*n*f.free$value+2*9)
    logf("[%s] AIC: %s",nm,paste(sprintf("%s=%.1f",names(aic),aic),collapse=" "))
    r$f.corner = f.corner; r$f.free = f.free; r$aic = aic
    res[[nm]] = r
    save(res,file=out.file)
}

### (D) fitted bivariate extremal coefficients at the two reference blocks of Figure 6 ###
theta.pair <- function(g,xi){ # g = gamma_12, xi = (xi_1, xi_2); manuscript eq. for theta_2^sBR
    lf = pnorm(xi,log.p=TRUE); val = 0
    for(k in 1:2){i = k; j = 3-k
        S = matrix(c(2*g,xi[i]-xi[j],xi[i]-xi[j],1),2)
        val = val + pmvnorm(upper=c(lf[j]-lf[i]+g,xi[i]),sigma=S,algorithm=Miwa(steps=512))[[1]]/exp(lf[i])
    }
    val
}
idx.ref <- sapply(list(c(0.25,0.25),c(0.25,0.75)),function(pr){
    target = c(quantile(loc[,1],pr[1]),quantile(loc[,2],pr[2])); which.min(colSums((t(loc)-target)^2))})
theta.map <- function(par8,cc){
    q = xi.parts(par8); xi = q$xi0 + cc
    sapply(idx.ref,function(j) sapply(1:D,function(i) if(i==j) 1 else theta.pair(q$G[i,j],xi[c(i,j)])))
}
emp <- sapply(idx.ref,function(j){u = 100; sapply(1:D,function(i) 2 - 2*sum(Z[,i]>u & Z[,j]>u)/(sum(Z[,i]>u)+sum(Z[,j]>u)))})
for(nm in c("p=1,q=0.95","p=10,q=0.95")){
    r = res[[nm]]
    m.med = theta.map(r$par.hat,r$c.med)
    chk = sapply(1:5,function(i){j = idx.ref[1]; pl = list(vario_fast(loc[c(i,j),],r$par.hat[1:4]),(r$xi0+r$c.med)[c(i,j)])
        if(i==j) 1 else V_bi_logskew(c(1,1),pl,alpha.para=FALSE)})
    m.cmin = theta.map(r$par.hat,min(r$c.grid)); m.cmax = theta.map(r$par.hat,max(r$c.grid))
    m.corner = theta.map(r$f.corner$par,c.anchor(r$f.corner$par,r$corners["SW",]))
    m.free = theta.map(r$f.free$par[1:8],r$f.free$par[9])
    mae = function(m) mean(abs(m-emp)[-idx.ref,])
    logf("[%s] check theta vs V_bi_logskew: %.2e", nm, max(abs(chk-m.med[1:5,1])))
    logf("[%s] max|dtheta| fixed par, c over grid anchors: %.4f ; SW-corner refit vs median: %.4f ; free-c refit vs median: %.4f",
         nm, max(abs(m.cmin-m.cmax)), max(abs(m.corner-m.med)), max(abs(m.free-m.med)))
    logf("[%s] mean|theta_fit - theta_emp|: median %.4f, corner %.4f, free-c %.4f", nm, mae(m.med), mae(m.corner), mae(m.free))
    res[[nm]]$theta = list(med=m.med,cmin=m.cmin,cmax=m.cmax,corner=m.corner,free=m.free,emp=emp,idx.ref=idx.ref)
}
save(res,file=out.file)
logf("done")
