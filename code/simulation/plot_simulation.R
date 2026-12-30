## Violin plots of the simulation study (main Figures 3, 4, 6 and 7 and the supplementary figures of E2 and E3), from
## results/sim_estimates.csv.gz. Writes figures/paper/nl/{sim_E1, sim_E2_block, sim_E2_block_supp, sim_E2_spectral, sim_E3}.pdf;
## sim_E3.pdf has one parameter per page (pages 1-6: r_0, pages 7-12: r_3).
##   Rscript code/simulation/plot_simulation.R
suppressMessages({ library(ggplot2); library(tidyr); library(patchwork) })
fig.dir = "figures/paper/nl"; dir.create(fig.dir, showWarnings = FALSE, recursive = TRUE)
E = read.csv("results/sim_estimates.csv.gz")
cols = c("#F8766D", "#619CFF", "#00BA38")                                 # red, blue, green (block spectral)
pn = c("lambda", "vartheta", "b1", "b2", "b3", "b4")
lab = c(lambda = "hat(lambda)", vartheta = "hat(vartheta)", b1 = "hat(b)[1]", b2 = "hat(b)[2]", b3 = "hat(b)[3]", b4 = "hat(b)[4]",
        theta.mae = "MAE(hat(theta)[2])")
th = theme(axis.text = element_text(size = 14), axis.title.x = element_text(size = 16), axis.title.y = element_text(size = 16),
           strip.text = element_text(size = 16), plot.title = element_text(hjust = 0.5, size = 16), legend.title = element_text(size = 16),
           legend.position = "none")
vio = function() geom_violin(position = position_dodge(width = 1), draw_quantiles = c(0.025, 0.5, 0.975), width = 1.5)
## one panel: violins of variable j by x and method m, true values as black dots
panel = function(S, j, xlab = NULL){ S$facet = lab[[j]]; T1 = S[!duplicated(S[, c("x", "m")]), ]
    p = ggplot(S, aes(x = x, y = .data[[j]], fill = m)) + vio() + facet_wrap(~ facet, labeller = label_parsed) + labs(x = xlab, y = NULL) + th
    if(j %in% pn) p = p + geom_point(data = T1, aes(x = x, y = .data[[paste0("true.", j)]], group = m), color = "black", size = 1,
                                     position = position_dodge(width = 1))
    p }

## ---- E1: spectral (u = 30, red) vs pairwise (blue) and block spectral (u = 30, green); 6 parameters + theta MAE ----
m1 = c("spectral_u30", "pairwise", "block_u30"); S = E[E$exp == "E1" & E$method %in% m1, ]
S$m = factor(S$method, m1, c("Spectral", "Pairwise", "Block")); S$x = "1"
p = wrap_plots(lapply(c(pn, "theta.mae"), function(j) panel(S, j) + scale_fill_manual(values = cols) + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())),
               nrow = 2, ncol = 4)
ggsave(file.path(fig.dir, "sim_E1.pdf"), p, width = 12, height = 7)

## ---- E2, cases 1-12: block spectral 3 x 3, u = 30 (green) vs u = 100 (purple) in the main text; spectral u = 30 vs 100 in the supplement ----
mk = function(S, vars, ncol, cl) wrap_plots(lapply(vars, function(j) panel(S, j, "Cases") + scale_fill_manual(values = cl)), ncol = ncol)
m2 = c("block_u30", "block_u100"); S = E[E$exp == "E2" & E$method %in% m2, ]
S$m = factor(S$method, m2, c("Block u=30", "Block u=100")); S$x = factor(S$case)
ggsave(file.path(fig.dir, "sim_E2_block.pdf"), mk(S, c("lambda", "vartheta", "b1", "b2", "theta.mae"), 2, c("#00BA38", "#C77CFF")), width = 10, height = 9)
ggsave(file.path(fig.dir, "sim_E2_block_supp.pdf"), mk(S, c("b3", "b4"), 2, c("#00BA38", "#C77CFF")), width = 10, height = 4)
m2 = c("spectral_u30", "spectral_u100"); S = E[E$exp == "E2" & E$method %in% m2, ]
S$m = factor(S$method, m2, c("u=30", "u=100")); S$x = factor(S$case)
ggsave(file.path(fig.dir, "sim_E2_spectral.pdf"), mk(S, c(pn, "theta.mae"), 2, cols[1:2]), width = 10, height = 12)

## ---- E3: score (red) vs spectral (blue); one parameter per page; pages 1-6 r_0 (p = 1), 7-12 r_3 ----
pdf(file.path(fig.dir, "sim_E3.pdf"), width = 14, height = 5, onefile = TRUE)
for(pp in c(1, 3)) for(j in pn){ S = E[E$exp == "E3" & E$p == pp, ]
    S$m = factor(S$method, c("score", "spectral"), c("Score", "Spectral")); S$x = factor(S$case)
    v = S[[j]]; tr = S[[paste0("true.", j)]]; T1 = S[!duplicated(S[, c("x", "m")]), ]
    p = ggplot(S, aes(x = x, y = .data[[j]], fill = m)) + vio() +
        geom_point(data = T1, aes(x = x, y = .data[[paste0("true.", j)]], group = m), color = "black", size = 1, position = position_dodge(width = 1)) +
        labs(x = "Cases", y = parse(text = lab[[j]]), fill = "Method") + th + coord_cartesian(ylim = range(quantile(v, c(0.001, 0.999)), tr))
    print(p) }
invisible(dev.off())
cat("written", file.path(fig.dir, c("sim_E1.pdf", "sim_E2_block.pdf", "sim_E2_block_supp.pdf", "sim_E2_spectral.pdf", "sim_E3.pdf")), sep = "\n")
