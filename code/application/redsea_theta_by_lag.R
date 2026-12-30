## Red Sea: extremal coefficients of the BR fits of the spectral, block spectral and pairwise likelihoods, by distance.
##   Rscript code/application/redsea_theta_by_lag.R > results/tables_redsea_checks/redsea_theta_by_lag.txt
source("code/R/model.R"); d = readRDS("data/redsea_sub_gev.rds"); L = d$loc.km
P = lapply(c(spectral = "", block = "_block60_u10o", pairwise = "_pairwise50"), function(l) readRDS(sprintf("results/redsea/redsea_sub_gev%s_k20.rds", l))$br$par[1:4])
TH = sapply(P, function(p) { G = vario.aniso(L, p[1], p[2], p[3], p[4]); 2*pnorm(sqrt(G/2))[upper.tri(G)] })
h = as.matrix(dist(L))[upper.tri(diag(nrow(L)))]
br = cut(h, c(0, 25, 50, 75, 100, 150, 200, 300, Inf))
cat("pairs per bin:\n"); print(table(br))
cat("mean theta by bin:\n"); print(round(apply(TH, 2, function(x) tapply(x, br, mean)), 3))
cat("mean signed block - pairwise by bin:\n"); print(round(tapply(TH[, "block"] - TH[, "pairwise"], br, mean), 3))
cat("max |block - pairwise| <= 50 km:", round(max(abs(TH[h <= 50, "block"] - TH[h <= 50, "pairwise"])), 3), "\n")
cat("mean |.| all pairs: block-pairwise", round(mean(abs(TH[, 2] - TH[, 3])), 3), " spectral-pairwise", round(mean(abs(TH[, 1] - TH[, 3])), 3), " spectral-block", round(mean(abs(TH[, 1] - TH[, 2])), 3), "\n")
cat("mean |.| pairs <= 50 km: block-pairwise", round(mean(abs(TH[h <= 50, 2] - TH[h <= 50, 3])), 3), " spectral-pairwise", round(mean(abs(TH[h <= 50, 1] - TH[h <= 50, 3])), 3), "\n")
