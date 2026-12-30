## Collect the replicates of run_task.R in results/sim_estimates.csv.gz, one row per fit.
##   Rscript code/simulation/collect.R
files = list.files(c("results/sim_nl", "results/sim_nl_block"), pattern = "\\.rds$", recursive = TRUE, full.names = TRUE); pn = c("lambda", "vartheta", paste0("b", 1:4))
keep = list(E1 = c("spectral_u30", "pairwise", "block_u30"), E2 = c("spectral_u30", "spectral_u100", "block_u30", "block_u100", "block5_u30"), E3 = c("spectral", "score"))
E = do.call(rbind, lapply(files, function(f){ r = readRDS(f); do.call(rbind, lapply(intersect(names(r$fits), keep[[r$exp]]), function(m){ z = r$fits[[m]]
    data.frame(exp = r$exp, p = r$p, case = r$case, rep = r$rep, method = m, n.obs = z$n.obs, t(z$est[pn]), t(setNames(r$truth[pn], paste0("true.", pn))), theta.mae = z$theta.mae, sec = z$sec) })) }))
f = gzfile("results/sim_estimates.csv.gz", "w"); write.csv(E, f, row.names = FALSE); close(f); cat(nrow(E), "fits\n")
