## Collect the simulation results into <out.prefix>_estimates.csv.gz (one row per fit), <out.prefix>_summary.txt (bias, sd, median error,
## IQR and RMSE by case) and <out.prefix>_figures.pdf. The estimates behind the paper:
##   Rscript code/simulation/collect.R "in.dir=c('results/sim_nl','results/sim_nl_block')" "out.prefix='results/sim'"
source("code/R/utils.R"); source("code/R/model.R"); source("code/simulation/design.R")
A = parse.args(list(in.dir = c("results/sim_nl", "results/sim_nl_block"), out.prefix = "results/sim"))
files = list.files(A$in.dir, pattern = "\\.rds$", recursive = TRUE, full.names = TRUE); logf("%d result files", length(files))
rows = lapply(files, function(f){ r = readRDS(f)
    do.call(rbind, lapply(names(r$fits), function(m){ z = r$fits[[m]]
        data.frame(exp = r$exp, p = r$p, case = r$case, rep = r$rep, method = m, n.obs = z$n.obs, t(z$est), t(setNames(r$truth, paste0("true.", par.names))),
                   theta.mae = z$theta.mae, sec = z$sec, evals = z$evals, sim.sec = r$info$sim.sec, value = z$value, check.names = FALSE) })) })
E = do.call(rbind, rows); f = gzfile(paste0(A$out.prefix, "_estimates.csv.gz"), "w"); write.csv(E, f, row.names = FALSE); close(f)
E$setting = ifelse(E$exp == "E3", paste0("E3, r_", E$p), E$exp)
sink(paste0(A$out.prefix, "_summary.txt"), split = TRUE)
for(st in unique(E$setting)) for(m in unique(E$method[E$setting == st])){ S = E[E$setting == st & E$method == m,]
    cat(sprintf("\n==== %s, %s: %d fits; median %d events (pairs x obs for pairwise); median fit time %.0f s ====\n",
                st, m, nrow(S), as.integer(median(S$n.obs)), median(S$sec)))
    cat("case | per parameter: bias (sd) [median error, IQR] RMSE | theta MAE\n")
    for(cs in sort(unique(S$case))){ Sc = S[S$case == cs,]
        cat(sprintf("%2d (%s) n=%d | %s | %.4f\n", cs, paste(Sc[1, paste0("true.", par.names)], collapse = ","), nrow(Sc),
            paste(sapply(setdiff(par.names, "xibar"), function(j){ e = Sc[[j]] - Sc[[paste0("true.", j)]]
                sprintf("%s %.3f(%.3f)[%.3f,%.3f] %.3f", j, mean(e), sd(e), median(e), IQR(e), sqrt(mean(e^2))) }), collapse = " | "), mean(Sc$theta.mae))) } }
sink()

## violin plots: one page per setting and parameter, methods side by side, true values as black dots
violin = function(x, at, w = 0.38, col){ x = x[is.finite(x)]; if(length(x) < 2 || diff(range(x)) == 0){ points(at, median(x), pch = 19, col = col); return() }
    dd = density(x, n = 256); y = dd$x; h = dd$y/max(dd$y)*w; polygon(c(at - h, rev(at + h)), c(y, rev(y)), col = adjustcolor(col, 0.6), border = col)
    segments(at - w/2, median(x), at + w/2, median(x), lwd = 2) }
cols = c("#c0392b", "#2c6fbb", "#27a35a", "#8e44ad")
pdf(paste0(A$out.prefix, "_figures.pdf"), width = 11, height = 4.2)
for(st in unique(E$setting)){ S = E[E$setting == st,]; ms = unique(S$method); cs = sort(unique(S$case)); nm = length(ms)
    for(j in setdiff(par.names, "xibar")){ par(mar = c(4, 4.5, 2.5, 1)); v = S[[j]]
        rng = quantile(v, c(0.005, 0.995), na.rm = TRUE)
        plot(NA, xlim = c(0.5, length(cs) + 0.5), ylim = range(rng, S[[paste0("true.", j)]]), xaxt = "n", xlab = "case", ylab = j,
             main = sprintf("%s: %s (%s)", st, j, paste(sprintf("%s = %s", ms, c("red", "blue", "green", "purple")[seq_len(nm)]), collapse = ", ")))
        axis(1, at = seq_along(cs), labels = cs)
        for(i in seq_along(cs)) for(k in seq_len(nm)){ at = i + (k - (nm + 1)/2)*0.8/nm
            violin(pmin(pmax(v[S$case == cs[i] & S$method == ms[k]], rng[1]), rng[2]), at, w = 0.35/nm, col = cols[k]) }
        points(seq_along(cs), sapply(cs, function(c0) S[[paste0("true.", j)]][S$case == c0][1]), pch = 19) } }
dev.off(); logf("written %s_{estimates.csv.gz, summary.txt, figures.pdf}", A$out.prefix)
