## Collect the estimates of the truncated extremal-t simulations (raw output in data/legacy, not in the repository):
##   results/truncated_t_maxstable.rds   max-stable data, three thresholds
##   results/truncated_t_pareto.csv      r_p-Pareto data (p = 1, 3), score matching and spectral likelihood
##   Rscript code/truncated_t/collect_truncated_t.R
e = new.env(); load("data/legacy/simulation_study_truncT_results_final_2000.RData", e)
saveRDS(list(est.mat.list = e$est.mat.list, par.truncT = e$par.truncT), "results/truncated_t_maxstable.rds")
rows = list()
for(p in c(1, 3)) for(f in list.files("data/legacy/simulation_pareto_5", pattern = sprintf("simulation_pareto_truncT_\\d+_%d.RData", p), full.names = TRUE)){
    e = new.env(); load(f, e); id = as.integer(sub(".*truncT_(\\d+)_.*", "\\1", f))
    for(i in seq_along(e$fit.truncT)) for(m in 1:2){ z = e$fit.truncT[[i]]; ok = is.numeric(z[[1]][[1]])
        rows[[length(rows) + 1]] = data.frame(p = p, rep = id, case = i, method = c("score", "spectral")[m], lambda = if(ok) z[[m]]$par[1] else NA,
                                              vartheta = if(ok) z[[m]]$par[2] else NA, true.lambda = e$par.truncT[i, 1], true.vartheta = e$par.truncT[i, 2]) } }
write.csv(do.call(rbind, rows), "results/truncated_t_pareto.csv", row.names = FALSE)
