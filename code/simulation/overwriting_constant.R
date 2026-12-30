## Constant c_B/|B| of the block-size table of Supplement H, for a Brown-Resnick model with gamma(h) = |h|/3 on the unit grid
## (closed form), and a Monte Carlo check of E(1/Ztilde_j) = E[W_j^{-1} r_B(W)^2]/2.
##   Rscript code/simulation/overwriting_constant.R        (3 x 3: 0.894, 5 x 5: 1.537, 15 x 15: 107.9)
cB = function(L, lam = 3, th = 1){ g = (as.matrix(dist(L))/lam)^th; B = nrow(L); s = 0
    for(j in 1:B) s = s + sum(exp(outer(g[j,], g[j,], "+") - g)); s/(2*B^2) }
win = function(w){ c0 = 8; h = (w - 1)/2; as.matrix(expand.grid((c0 - h):(c0 + h), (c0 - h):(c0 + h))) }
for(w in c(3, 5, 15)){ L = win(w); cat(sprintf("%2dx%-2d c_B/|B| = %.3f\n", w, w, cB(L)/nrow(L))) }
## mean over the windows centred at every site of the 15 x 15 grid
G = as.matrix(expand.grid(1:15, 1:15))
for(w in c(3, 5)){ h = (w - 1)/2; v = sapply(1:225, function(i){ s = which(abs(G[,1] - G[i,1]) <= h & abs(G[,2] - G[i,2]) <= h); if(length(s) >= 3) cB(G[s,])/length(s) else NA })
    cat(sprintf("%dx%d windows: mean c_B/|B| over windows %.3f\n", w, w, mean(v, na.rm = TRUE))) }
## Monte Carlo check on a 3 x 3 window: Ztilde = P W'/r_B(W'), with W' ~ W tilted by r_B(W) and P unit Pareto
set.seed(1); L = win(3); B = nrow(L); g = as.matrix(dist(L))/3
C = 3 - g; Lc = chol(C)                                                      # covariance with semivariogram g
n = 2e6; Gs = matrix(rnorm(n*B), n) %*% Lc; W = exp(sweep(Gs, 2, diag(C)/2)); rB = rowMeans(W)
wt = rB/mean(rB); P = 1/runif(n)                                             # tilt by r_B(W) (E r_B(W) = 1)
mc = colSums(wt*W^-1*rB*(1/P))/n                                             # E(1/Ztilde_j)
cat(sprintf("MC sum_j E(1/Ztilde_j) = %.3f  vs  closed form c_B = %.3f  (mean r_B(W) %.4f)\n", sum(mc), cB(L), mean(rB)))
