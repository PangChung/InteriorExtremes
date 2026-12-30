## Full max-stable Brown-Resnick log density in small dimension (Wadsworth and Tawn, 2014), used to time a Vecchia
## likelihood in code/application/time_sub.R. Z: n x D matrix with unit Frechet margins; Sig: a covariance matrix with
## semivariogram Gam. Normal probabilities: pnorm (dimension 1), pbvn of code/R/model.R (2), mvtnorm with the Miwa algorithm (>= 3).
pmvn.rows <- function(X, S){ X = as.matrix(X); d = ncol(X)
    if(d == 1) return(pnorm(X[,1]/sqrt(S[1,1])))
    if(d == 2){ s = sqrt(diag(S)); return(pbvn(X[,1]/s[1], X[,2]/s[2], S[1,2]/(s[1]*s[2]))) }
    apply(X, 1, function(x) max(mvtnorm::pmvnorm(upper = x, sigma = S, algorithm = mvtnorm::Miwa())[1], 0)) }
## V(z): exponent function
br.V <- function(Z, Sig){ D = ncol(Z); if(D == 1) return(1/Z[,1])
    rowSums(matrix(sapply(1:D, function(i){ E = log(Z[,-i,drop=FALSE]/Z[,i]) + rep(diag(Sig)[-i]/2 + Sig[i,i]/2 - Sig[i,-i], each = nrow(Z))
        T = diag(1, D - 1); T = if(i == 1) cbind(-1, T) else if(i == D) cbind(T, -1) else cbind(T[,1:(i-1)], -1, T[,i:(D-1)])
        pmvn.rows(E, T %*% Sig %*% t(T))/Z[,i] }), nrow = nrow(Z))) }
## -V_I(z): minus the partial derivative of V with respect to z_I (I non-empty), on the log scale
br.lnVI <- function(Z, Sig, I){ D = ncol(Z); nI = length(I); L = log(Z)
    if(D == 1) return(-2*L[,1])
    SI = Sig[I,I,drop=FALSE]; sII = diag(Sig)[I]; RI = chol(SI); SIi = chol2inv(RI); qI = rowSums(SIi); qs = sum(qI); AI = SIi - tcrossprod(qI)/qs
    sq = sum(sII*qI); LI = L[,I,drop=FALSE]
    lp = -((nI-1)/2*log(2*pi) + sum(log(diag(RI))) + log(qs)/2 + rowSums(LI)) - (sum(sII*(SIi %*% sII))/4 - sq^2/(4*qs) + sq/qs - 1/qs)/2 -
         (rowSums((LI %*% AI)*LI) + c(LI %*% (qI*(2 - sq)/qs + SIi %*% sII)))/2
    if(nI == D) return(lp)
    Si = chol2inv(chol(Sig)); q = rowSums(Si); A = Si - tcrossprod(q)/sum(q); O = setdiff(1:D, I)
    G = chol2inv(chol(A[O,O,drop=FALSE])); sD = diag(Sig)
    mu = -G %*% (A[O,I,drop=FALSE] %*% t(LI) + c(((q - q*sum(q*sD)/2)/sum(q) + (Si %*% sD)/2)[O]))
    lp + log(pmvn.rows(L[,O,drop=FALSE] - t(mu), G)) }
set.parts <- function(n){ if(n == 1) return(list(list(1))); out = list()
    for(p in set.parts(n - 1)){ for(k in seq_along(p)){ q = p; q[[k]] = c(q[[k]], n); out = c(out, list(q)) }; out = c(out, list(c(p, list(n)))) }; out }
.parts = lapply(1:6, set.parts)
## log density of the max-stable BR vector, per row: log sum over partitions of prod_tau (-V_tau) - V
br.ldens <- function(Z, Sig){ Z = as.matrix(Z); D = ncol(Z)
    if(D == 1) return(-2*log(Z[,1]) - 1/Z[,1])
    subs = unlist(lapply(1:D, function(k) combn(D, k, simplify = FALSE)), recursive = FALSE); key = sapply(subs, paste, collapse = ",")
    LV = sapply(subs, function(I) br.lnVI(Z, Sig, I)); if(!is.matrix(LV)) LV = matrix(LV, nrow = nrow(Z)); colnames(LV) = key
    terms = sapply(.parts[[D]], function(p) rowSums(LV[, sapply(p, function(t) paste(sort(t), collapse = ",")), drop = FALSE]))
    if(!is.matrix(terms)) terms = matrix(terms, nrow = nrow(Z)); m = apply(terms, 1, max)
    m + log(rowSums(exp(terms - m))) - br.V(Z, Sig) }
