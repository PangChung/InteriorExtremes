## Thin-plate regression spline basis of rank k over the sites (Wood, 2003; package mgcv) without its constant and linear functions: k - 3
## functions with mean zero and unit standard deviation, orthogonal to each other and to the coordinates.
thin.plate <- function(loc, k){ d = data.frame(x = loc[,1], y = loc[,2]); xy = cbind(d$x - mean(d$x), d$y - mean(d$y))
    A = cbind(xy, mgcv::smoothCon(mgcv::s(x, y, bs = "tp", k = k), data = d, knots = NULL, absorb.cons = TRUE)[[1]]$X); q = qr(A, tol = 1e-7); j = seq_len(q$rank); stopifnot(q$rank == k - 1)
    B = qr.Q(q)[, j]*sqrt(nrow(loc)); sg = sign(colSums(B*A[, q$pivot[j]])); sg[sg == 0] = 1; (B %*% diag(sg))[, -(1:2)] }
