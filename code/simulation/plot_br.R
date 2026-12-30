## Brown-Resnick study (Supplement E.3; code/simulation/run_br.R): writes results/sim_br_{estimates.csv, summary.txt} and
## figures/paper/nl/sim_BR.pdf, violins of the estimates by case: spectral (red), pairwise (blue) and block spectral with 3 x 3
## windows (green), all at u = 30, with the true values as black dots.
##   Rscript code/simulation/plot_br.R
suppressMessages({ library(ggplot2); library(tidyr) })
## with replicate files in results/sim_br, collect them first; otherwise use the collected estimates
files = list.files("results/sim_br", pattern = "^BR_c.*\\.rds$", full.names = TRUE)
if(length(files)){
    E = do.call(rbind, lapply(files, function(f){ r = readRDS(f)
        do.call(rbind, lapply(setdiff(names(r$fits), "block_u20"), function(m){ z = r$fits[[m]]
            data.frame(case = r$case, rep = r$rep, method = m, lambda = z$est[1], vartheta = z$est[2], true.lambda = r$truth[1], true.vartheta = r$truth[2],
                       n.obs = z$n.obs, value = z$value, conv = z$conv, n.agree = sum((z$start.values - z$value)*z$n.obs < 0.01), theta.mae = z$theta.mae, sec = z$sec,
                       sim.sec = r$info$sim.sec, row.names = NULL) })) }))
    write.csv(E, "results/sim_br_estimates.csv", row.names = FALSE)
}
E = read.csv("results/sim_br_estimates.csv")

sink("results/sim_br_summary.txt", split = TRUE)
cat(sprintf("Brown-Resnick study (Supplement E.3), %d data sets, n = 500, 15 x 15 grid; code/simulation/run_br.R\n", nrow(unique(E[, c("case", "rep")]))))
cat("n.agree: number of the 4 starts that reach the best total objective to within 0.01\n")
for(m in unique(E$method)){ S = E[E$method == m,]
    cat(sprintf("\n==== %s: %d fits; median %s events; median fit time %.1f s (mean %.1f s); conv != 0: %d; fits where < 2 starts agree: %d ====\n", m, nrow(S),
                format(median(S$n.obs), big.mark = ","), median(S$sec), mean(S$sec), sum(S$conv != 0), sum(S$n.agree < 2)))
    cat("case (lambda, vartheta) n | lambda: bias (sd) RMSE rel.bias | vartheta: bias (sd) RMSE rel.bias | theta MAE\n")
    for(cs in sort(unique(S$case))){ Sc = S[S$case == cs,]; el = Sc$lambda - Sc$true.lambda; ev = Sc$vartheta - Sc$true.vartheta
        cat(sprintf("%d (%g, %g) %d | %.3f (%.3f) %.3f %+.1f%% | %.3f (%.3f) %.3f %+.1f%% | %.4f\n", cs, Sc$true.lambda[1], Sc$true.vartheta[1], nrow(Sc),
                    mean(el), sd(el), sqrt(mean(el^2)), 100*mean(el)/Sc$true.lambda[1], mean(ev), sd(ev), sqrt(mean(ev^2)), 100*mean(ev)/Sc$true.vartheta[1],
                    mean(Sc$theta.mae))) } }
tm = tapply(E$sec, E$method, mean); cat(sprintf("\nmean fit time (one core): %s; pairwise / spectral %.0f, pairwise / block_u30 %.0f\n",
    paste(sprintf("%s %.1f s", names(tm), tm), collapse = ", "), tm[["pairwise"]]/tm[["spectral_u30"]], tm[["pairwise"]]/tm[["block_u30"]]))
sink()

## figure
m3 = c("spectral_u30", "pairwise", "block_u30"); S = E[E$method %in% m3,]
S$m = factor(S$method, m3, c("Spectral", "Pairwise", "Block")); L = pivot_longer(S[, c("case", "m", "lambda", "vartheta")], c(lambda, vartheta))
L$facet = factor(L$name, c("lambda", "vartheta"), c("hat(lambda)", "hat(vartheta)"))
T1 = unique(S[, c("case", "m", "true.lambda", "true.vartheta")]); T1 = pivot_longer(T1, c(true.lambda, true.vartheta))
T1$facet = factor(T1$name, c("true.lambda", "true.vartheta"), c("hat(lambda)", "hat(vartheta)"))
p = ggplot(L, aes(x = factor(case), y = value, fill = m)) +
    geom_violin(position = position_dodge(width = 1), draw_quantiles = c(0.025, 0.5, 0.975), width = 1.5) +
    geom_point(data = T1, aes(x = factor(case), y = value, group = m), color = "black", size = 1, position = position_dodge(width = 1)) +
    facet_wrap(~ facet, scales = "free", ncol = 2, nrow = 1, labeller = label_parsed) + labs(x = "Cases", y = "Value") +
    scale_fill_manual(values = c("#F8766D", "#619CFF", "#00BA38")) +
    theme(axis.text = element_text(size = 14), strip.text = element_text(size = 16), axis.title.x = element_text(size = 16),
          axis.title.y = element_text(size = 16), plot.title = element_text(hjust = 0.5, size = 16), legend.title = element_text(size = 16),
          legend.position = "none")
fig.dir = "figures/paper/nl"; dir.create(fig.dir, showWarnings = FALSE, recursive = TRUE)
ggsave(file.path(fig.dir, "sim_BR.pdf"), p, width = 10, height = 4)
cat("written results/sim_br_{estimates.csv, summary.txt} and", file.path(fig.dir, "sim_BR.pdf"), "\n")
