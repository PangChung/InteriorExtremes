## Tables of the applications (Tables 2 and 3, Supplement Tables 2, 3 and 4) and the numbers of Section 6 and Supplement G.2, from the fits in
## results/florida and results/redsea. Standard errors: Florida p = 1, sandwich; p = 10, Inf, inverse observed information; Red Sea, jackknife.
## Writes results/tables_application/{tab_florida, tab_redsea, tab_stability, tab_full_florida, tab_full_redsea}.tex and numbers.txt.
##   Rscript code/application/tables_application.R [time]      (time: measure again the seconds per evaluation of the Red Sea likelihoods)
source("code/R/utils.R"); src(); out.dir = "results/tables_application"; dir.create(out.dir, showWarnings = FALSE)
num = function(x, k) sub("^-(0\\.0+)$", "\\1", formatC(unname(x), format = "f", digits = k)); int = function(x) formatC(x, big.mark = ",", format = "d")
gain = function(r) r$n*(r$br$value - r$sbr$value); tex = function(cells) paste0(paste(cells, collapse = " & "), " \\\\")
save.tab = function(rows, f) writeLines(rows, file.path(out.dir, f)); lines = character(0); say = function(...) lines <<- c(lines, sprintf(...))

### Florida ###
d = readRDS("data/florida.rds"); F = lapply(c("1" = "1", "10" = "10", "Inf" = "Inf"), function(p) readRDS(sprintf("results/florida/florida_p%s.rds", p)))
SM = readRDS("results/florida/score_matching.rds"); se.of = function(p, m) F[[p]]$se[[if(p == "1") "sandwich" else "hessian"]][[m]]; k = c(2, 3, 2, 3); rows = character(0)
for(p in names(F)){ r = F[[p]]; pl = if(p == "Inf") "$\\infty$" else p; est = function(x) sapply(1:4, function(i) num(x[i], k[i])); se = function(x) paste0("(", est(x), ")")
    if(SM[[p]]$convergence == 0) rows = c(rows, tex(c("$\\textrm{BR}^{sm}$", pl, int(SM[[p]]$n), est(SM[[p]]$par), "--", "--")), tex(c("", "", "", se(SM[[p]]$se), "", "")))
    rows = c(rows, tex(c("BR", pl, int(r$n), est(r$br$par), "--", "0")), tex(c("", "", "", se(se.of(p, "br")), "", "")),
             tex(c("sBR", pl, int(r$n), est(r$sbr$par), num(sd(d$basis %*% r$sbr$q[-(1:4)]), 2), num(gain(r), 1))), tex(c("", "", "", se(se.of(p, "sbr")), "", "")))
    say("Florida p = %s: %d events in %d storms", p, r$n, r$units) }
save.tab(rows, "tab_florida.tex")

### Red Sea ###
d = readRDS("data/redsea_sub_gev.rds"); K = lap.basis(d$loc.km, 20); loc = d$loc.km/d$loc.unit; h = as.matrix(dist(d$loc.km))
R = lapply(c(spectral = "spectral", block = "block60_u10", pairwise = "pairwise"), function(f) readRDS(sprintf("results/redsea/redsea_%s.rds", f)))
if("time" %in% commandArgs(TRUE)){ ll = list(spectral = make.ll(d$Z[rowMeans(d$Z) > d$u,]/d$u), block = make.ll.block(block.data(d$Z, tile.blocks(d$loc.km, 60), 10)), pairwise = make.ll.pair(d$Z, which(upper.tri(h) & h <= 50, arr.ind = TRUE)))
    saveRDS(t(sapply(names(R), function(l) sapply(c(BR = "br", sBR = "sbr"), function(m){ q = R[[l]][[m]]$q; median(replicate(5, system.time({ G = vario.aniso(loc, q[1], q[2], q[3], q[4])
        xi = if(m == "br") rep(0, nrow(loc)) else 1 + c(K %*% q[-(1:4)]); ll[[l]](scale.vario(G, xi), xi) })[[3]])) }))), "results/redsea/redsea_time.rds") }
TM = readRDS("results/redsea/redsea_time.rds"); lab = c(spectral = "Spectral", block = "Block spectral", pairwise = "Pairwise"); rows = character(0)
for(l in names(R)){ r = R[[l]]; se = function(m) paste0("(", num(r$se[[m]][1:4], 2), ")")
    rows = c(rows, tex(c(lab[[l]], "BR", num(r$br$par, 2), "--", "0", num(TM[l, "BR"], 3))), tex(c("", "", se("br"), "", "", "")),
             tex(c("", "sBR", num(r$sbr$par[1:4], 2), num(sd(K %*% r$sbr$q[-(1:4)]), 2), num(gain(r), 1), num(TM[l, "sBR"], 3))), tex(c("", "", se("sbr"), "", "", "")))
    say("Red Sea, %s: %d terms from %d years", l, r$n, r$units) }
save.tab(rows, "tab_redsea.tex")
## stability of the block fits (BR model): mean extremal coefficients of the pairs at distances near 30 and 60 km
near = lapply(c(30, 60), function(x) which(upper.tri(h) & abs(h - x) <= 5, arr.ind = TRUE)); f = function(q){ G = vario.aniso(loc, q[1], q[2], q[3], q[4]); c(100*q[1], q[2], sapply(near, function(P) mean(2*pnorm(sqrt(G[P]/2))))) }
save.tab(sapply(list(c(60, 10), c(80, 10), c(60, 5)), function(w){ r = readRDS(sprintf("results/redsea/redsea_block%g_u%g.rds", w[1], w[2])); Q = t(sapply(r$jackknife, function(z) f(z$br))); m = nrow(Q)
    se = sqrt((m - 1)/m*colSums(sweep(Q, 2, colMeans(Q))^2)); tex(c(sprintf("%g km, $u=%g$", w[1], w[2]), int(r$n), r$units, sprintf(c("%.1f (%.1f)", "%.2f (%.2f)", "%.3f (%.3f)", "%.3f (%.3f)"), f(r$br$q), se))) }), "tab_stability.tex")

### all estimates ###
full = function(fits, se.of, k, f){ J = length(fits[[1]]$sbr$q) - 4; k = c(k, rep(2, J)); cell = function(x, s, i) if(is.na(x[i])) "--" else sprintf("%s (%s)", num(x[i], k[i]), num(s[i], k[i]))
    rows = sapply(seq_len(4 + J), function(i) tex(c(c("$\\lambda$ (km)", "$\\vartheta$", "$\\zeta$", "$m$", sprintf("$b_{%d}$", seq_len(J)))[i], unlist(lapply(names(fits), function(l) c(cell(fits[[l]]$br$par, se.of(l, "br"), i), cell(fits[[l]]$sbr$par, se.of(l, "sbr"), i)))))))
    save.tab(c(rows, "\\hline", tex(c("gain", unlist(lapply(fits, function(r) c("0", num(gain(r), 1))))))), f) }
full(F, se.of, c(2, 3, 2, 3), "tab_full_florida.tex"); full(R, function(l, m) R[[l]]$se[[m]], c(1, 2, 2, 2), "tab_full_redsea.tex")

### extremal coefficients over all pairs of sites (extcoef_fitted.R) ###
E = lapply(c(names(F), names(R)), function(l) readRDS(sprintf("results/extcoef_fitted/%s.rds", l))); names(E) = c(paste("Florida p =", names(F)), paste("Red Sea,", names(R)))
for(l in names(E)){ M = E[[l]]; u = upper.tri(M$BR); a = abs(M$BR - M$emp); b = abs(M$sBR - M$emp)
    say("%s: mean absolute difference from the empirical coefficients BR %.3f, sBR %.3f; sBR closer on average for %d of %d reference sites; largest |sBR - BR| %.3f", l, mean(a[u]), mean(b[u]), sum(colSums(b) < colSums(a)), nrow(a), max(abs(M$sBR - M$BR))) }
B = E[["Red Sea, block"]]$BR; P = E[["Red Sea, pairwise"]]$BR; say("Red Sea, BR fits: mean absolute difference between the block spectral and pairwise coefficients %.3f", mean(abs(B - P)[upper.tri(B)]))
writeLines(lines, file.path(out.dir, "numbers.txt")); cat(lines, sep = "\n")
