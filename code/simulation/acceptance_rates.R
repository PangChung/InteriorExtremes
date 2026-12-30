## Table 1: acceptance rates (%) of the rejection sampler of r_p-Pareto processes from r_0-Pareto proposals, for a Brown-Resnick
## model with gamma(h) = h/2 on the grid {1,...,sqrt(D)}^2, 10^5 draws per D, with the constants M = D^{p-1-1/p} (Dombry et al., 2024)
## and M* = D^{1-1/p} (this paper). The exact rate is kappa(A_{r_p})/M, with kappa(A_{r_p}) = D E[r_p(w)] for the angles w.
## Writes results/tables_simulation/{acceptance_rates.txt, tab_acceptance_rates.tex}.
##   Rscript code/simulation/acceptance_rates.R
source("code/R/model.R"); source("code/R/simulate.R")
set.seed(20261209); n = 1e5; Ds = c(4, 16, 64, 100); ps = c(2, 3, 5, 10)
fmt = function(x) if(x == 0) "0" else if(x < 0.01) "<0.01" else if(x < 1) sprintf("%.2f", x) else sprintf("%.1f", x)
out = character(0); say = function(...){ s = sprintf(...); cat(s, "\n"); out <<- c(out, s) }
tab = matrix("", length(ps), length(Ds), dimnames = list(paste0("p=", ps), paste0("D=", Ds))); ex = tab
## format of the percentages in the table
fmt.tex = function(x) if(x >= 10) sprintf("%.1f", x) else if(x >= 0.01) formatC(signif(x, 2), format = "fg", digits = 2, flag = "#") else {
    e = floor(log10(x)); sprintf("$%.1f\\times10^{%d}$", x/10^e, e) }
for(iD in seq_along(Ds)){ D = Ds[iD]; g = seq_len(sqrt(D)); loc = as.matrix(expand.grid(g, g))
    S = make.sampler(vario.iso(as.matrix(dist(loc)), 2, 1), rep(0, D))
    t0 = proc.time()[3]; w = simu.angles(n, S); R = 1/runif(n); X = R*D*w                  # r_0(X) = R: exact r_0-Pareto
    say("==== D = %d (%.0f s) ====", D, proc.time()[3] - t0)
    for(ip in seq_along(ps)){ p = ps[ip]; rp = r.p(X, p); kap = D*mean(r.p(w, p)); kse = D*sd(r.p(w, p))/sqrt(n)
        Mref = D^(p - 1 - 1/p); Ms = D^(1 - 1/p)
        e.ref = 100*mean(rp > Mref); e.s = 100*mean(rp > Ms); t.ref = 100*kap/Mref; t.s = 100*kap/Ms
        acc = rp > Ms; ret = mean(R[acc] > Ms)                                             # Z = X/M_star; r_0(Z) > 1 <=> R > M_star
        say("p = %2d: kappa(A_rp) = %.4f (se %.4f) in [1, %.3f] | M: empirical %s %% (n = %d), exact %.3g %% | M*: empirical %.2f %%, exact %.2f %% | ratio exact %.4g = D^(p-2) %.4g | retention %.4f vs 1/kappa %.4f",
            p, kap, kse, D^(1 - 1/p), fmt(e.ref), sum(rp > Mref), t.ref, e.s, t.s, t.s/t.ref, D^(p - 2), ret, 1/kap)
        tab[ip, iD] = sprintf("%s/%s", fmt(e.ref), fmt(e.s)); ex[ip, iD] = sprintf("%s/%s", fmt.tex(t.ref), fmt.tex(t.s)) } }
say("==== Table 1 (empirical %%, M / M_star, same draws) ===="); for(i in seq_len(nrow(tab))) say("%s: %s", rownames(tab)[i], paste(tab[i,], collapse = " | "))
say("==== exact acceptance percentages kappa(A_rp)/M (M / M_star), LaTeX rows ====")
rows = sprintf("$p=%d$ & %s \\\\", ps, apply(ex, 1, paste, collapse = " & ")); for(r in rows) say("%s", r)
writeLines(out, "results/tables_simulation/acceptance_rates.txt"); writeLines(rows, "results/tables_simulation/tab_acceptance_rates.tex")
