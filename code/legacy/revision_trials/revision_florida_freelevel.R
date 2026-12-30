## Trial: Florida fits with a free mean loading, profile likelihoods, sandwich standard errors and extremal coefficients.

rm(list=ls())
ncores = 13
args <- commandArgs(TRUE); for (arg in args) eval(parse(text = arg))
library(parallel); library(mvtnorm); library(matrixStats)
source("code/legacy/simulation.R")
source("code/legacy/exponent_functions.R")
set.seed(20261204)
out.file = "data/legacy/revision_florida_freelevel.RData"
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

library(numDeriv)
cluster.id <- function(idx){cumsum(c(1,diff(idx) > 24))}
load("data/legacy/revision_florida_anchor.RData") # res: p=10 results (profile, SW-corner and free-level refits)
res10 = res[["p=10,q=0.95"]]; res = list()
godambe <- function(fun.vec,par,free,cl,r=4){
    f <- function(t){pp = par; pp[free] = t; fun.vec(pp)}
    S = numDeriv::jacobian(f,par[free],method="simple")
    H = numDeriv::hessian(function(t) sum(f(t)),par[free],method.args=list(r=r))
    Hi = tryCatch(solve(H),error=function(e) NULL)
    if(is.null(Hi)) return(list(se=rep(NA,length(free)),eig=eigen(H,only.values=TRUE)$values))
    list(se=sqrt(pmax(diag(Hi %*% crossprod(rowsum(S,cl)) %*% Hi),0)),eig=eigen(H,only.values=TRUE)$values)
}
c.low = -60 # the likelihood is flat as the level tends to -infinity (Brown-Resnick limit with gamma_C), see the log
for(nm in c("p=10,q=0.95","p=1,q=0.95","p=Inf,q=0.95")){
    s = sets[[nm]]; X = Z[s$idx,,drop=FALSE]/s$u; Wm = wet[s$idx,,drop=FALSE]; cl = cluster.id(s$idx)
    dat = wet.list(X,Wm); ll = make.ll(dat); n = length(dat)
    par.hat = res.spectral[[nm]]$sbr$par; br = res.spectral[[nm]]$br; xp = xi.parts(par.hat)
    c.med = c.anchor(par.hat,c(0,0),xp)
    nll.hat = -mean(ll(xp$G,xp$xi0 + c.med))
    r = list(n=n,par.hat=par.hat,c.med=c.med,nll.hat=nll.hat)
    if(nm=="p=1,q=0.95"){
        rx = range(loc[,1]); ry = range(loc[,2])
        corners = rbind(SW=c(rx[1],ry[1]),SE=c(rx[2],ry[1]),NW=c(rx[1],ry[2]),NE=c(rx[2],ry[2]),centre=c(mean(rx),mean(ry)))
        c.grid = sapply(1:D,function(i) c.anchor(par.hat,loc[i,],xp)); c.corn = apply(corners,1,function(a) c.anchor(par.hat,a,xp))
        rng = range(c(c.grid,c.corn)); w = diff(rng)
        c.seq = sort(unique(c(seq(rng[1]-w,rng[2]+w,length.out=25),c.med)))
        prof = sapply(c.seq,function(cc) -n*mean(ll(xp$G,xp$xi0+cc)))
        logf("[%s] profile at fitted par: c over grid anchors [%.3f,%.3f]; loglik range over that interval %.1f; loglik at c=-60 %.1f, at c=+60 %.1f, at c_med %.1f",
             nm,rng[1],rng[2],diff(range(-prof[c.seq>=rng[1] & c.seq<=rng[2]])),-n*mean(ll(xp$G,xp$xi0-60)),-n*mean(ll(xp$G,xp$xi0+60)),-n*nll.hat)
        r$c.grid = c.grid; r$c.corn = c.corn; r$corners = corners; r$c.seq = c.seq; r$prof = prof
        init = c(par.hat,c.seq[which.min(prof)])
    } else if(nm=="p=10,q=0.95"){
        r[c("c.grid","c.corn","corners","c.seq","prof","f.corner")] = res10[c("c.grid","c.corn","corners","c.seq","prof","f.corner")]
        init = res10$f.free$par
    } else init = c(par.hat,c.med)
    obj.free <- function(p){
        if(any(p[1:8] < lb | p[1:8] > ub) | p[9] < c.low) return(Inf)
        q = xi.parts(p[1:8]); -mean(ll(q$G,q$xi0 + p[9]))
    }
    t0 = proc.time()[3]
    f.free = if(nm=="p=10,q=0.95") res10$f.free else optim(init,obj.free,method="L-BFGS-B",lower=c(lb,c.low),upper=c(ub,Inf),control=list(maxit=1000))
    q = xi.parts(f.free$par[1:8])
    lim.minus = -mean(ll(q$G - 0.5*outer(q$xi0,q$xi0,"-")^2,rep(0,D))) # BR with gamma_C (level -> -infinity)
    lim.plus = -mean(ll(q$G,rep(0,D)))                                  # BR with gamma   (level -> +infinity)
    logf("[%s] free-level fit: nll %.6f (anchored at median %.6f; BR %.6f), par %s, %.1f min; limits at fitted (gamma,eta): level->-inf %.6f, level->+inf %.6f",
         nm,f.free$value,nll.hat,br$value,paste(round(f.free$par,4),collapse=","),(proc.time()[3]-t0)/60,lim.minus,lim.plus)
    aic = c(BR=2*n*br$value+2*4, sBR.anchored=2*n*nll.hat+2*8, sBR.free=2*n*f.free$value+2*9)
    logf("[%s] AIC: %s",nm,paste(sprintf("%s=%.1f",names(aic),aic),collapse=" "))
    r$f.free = f.free; r$aic = aic; r$lim = c(minus=lim.minus,plus=lim.plus)
    res[[nm]] = r; save(res,file=out.file)
    ## sandwich standard errors (scores summed within storms); if the level is at the flat -infinity side, it is held fixed
    if(nm!="p=Inf,q=0.95"){
        t0 = proc.time()[3]
        fv <- function(p) ll(xi.parts(p[1:8])$G,xi.parts(p[1:8])$xi0 + p[9])
        free = if(f.free$par[9] < -10) 1:8 else 1:9
        g = tryCatch(godambe(fv,f.free$par,free,cl),error=function(e) list(se=rep(NA,length(free)),eig=NA))
        se = rep(NA,9); se[free] = g$se
        logf("[%s] sandwich SEs (free = %s): %s ; Hessian eigenvalues range %s ; %.1f min",nm,paste(range(free),collapse=":"),
             paste(round(se,4),collapse=","),paste(signif(range(g$eig),3),collapse=" to "),(proc.time()[3]-t0)/60)
        res[[nm]]$se = se; res[[nm]]$eig = g$eig; save(res,file=out.file)
    }
}

### fitted bivariate extremal coefficients at the two reference blocks of Figure 6 ###
theta.pair <- function(g,xi){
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
    G = if(cc < -50) q$G - 0.5*outer(q$xi0,q$xi0,"-")^2 else q$G; if(cc < -50) xi = rep(0,D)
    sapply(idx.ref,function(j) sapply(1:D,function(i) if(i==j) 1 else theta.pair(G[i,j],xi[c(i,j)])))
}
emp <- sapply(idx.ref,function(j){u = 100; sapply(1:D,function(i) 2 - 2*sum(Z[,i]>u & Z[,j]>u)/(sum(Z[,i]>u)+sum(Z[,j]>u)))})
br.map <- function(par4) {G = Gam.fun(c(par4,0,0,0,0)); sapply(idx.ref,function(j) sapply(1:D,function(i) if(i==j) 1 else 2*pnorm(sqrt(G[i,j]/2))))}
for(nm in names(res)){
    r = res[[nm]]
    m.anch = theta.map(r$par.hat,r$c.med)
    m.free = theta.map(r$f.free$par[1:8],r$f.free$par[9])
    m.br = br.map(res.spectral[[nm]]$br$par[1:4])
    mae = function(m) mean(abs(m-emp)[-idx.ref,])
    logf("[%s] mean|theta_fit - theta_emp| (reference blocks): BR %.4f, sBR anchored %.4f, sBR free level %.4f; max|free - anchored| %.4f",
         nm, mae(m.br), mae(m.anch), mae(m.free), max(abs(m.free-m.anch)))
    res[[nm]]$theta = list(anchored=m.anch,free=m.free,br=m.br,emp=emp,idx.ref=idx.ref)
}
save(res,file=out.file)
logf("done")
