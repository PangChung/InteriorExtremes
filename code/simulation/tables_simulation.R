## Summary table of the simulation study (Supplement Table 1) and the numbers of Section 5.2 and Supplement G.1, from
## results/sim_estimates.csv.gz. Writes results/tables_simulation/{tab_sim_summary.tex, sim_numbers.txt}.
##   Rscript code/simulation/tables_simulation.R
E = read.csv("results/sim_estimates.csv.gz"); out.dir = "results/tables_simulation"; dir.create(out.dir, showWarnings = FALSE); bn = paste0("b", 1:4)
B = as.matrix(E[, bn]); Bt = as.matrix(E[, paste0("true.", bn)]); E$err.b = sqrt(rowSums((B - Bt)^2)); E$skewed = rowSums(Bt^2) > 0
E$ratio = ifelse(E$skewed, sqrt(rowSums(B^2)/rowSums(Bt^2)), NA); E$wrong = E$skewed & rowSums(B*Bt) < 0
E$set = ifelse(E$exp == "E3", paste0("E3_r", ifelse(E$p == 1, 0, 3)), E$exp)
rows = list(c("E1, spectral ($u=30$)", "E1", "spectral_u30"), c("E1, pairwise", "E1", "pairwise"), c("E1, block ($u=30$)", "E1", "block_u30"),
            c("E2, spectral ($u=30$)", "E2", "spectral_u30"), c("E2, spectral ($u=100$)", "E2", "spectral_u100"), c("E2, block ($u=30$)", "E2", "block_u30"),
            c("E2, block ($u=100$)", "E2", "block_u100"), c("E2, block $5\\times5$ ($u=30$)", "E2", "block5_u30"), c("E3, $r_0$, spectral", "E3_r0", "spectral"),
            c("E3, $r_0$, score", "E3_r0", "score"), c("E3, $r_3$, spectral", "E3_r3", "spectral"), c("E3, $r_3$, score", "E3_r3", "score"))
int = function(x) formatC(as.integer(round(x)), format = "d", big.mark = ","); lines = character(0); say = function(...) lines <<- c(lines, sprintf(...))
tab = sapply(rows, function(k){ S = E[E$set == k[2] & E$method == k[3],]; by = function(f) sapply(split(S, S$case), f)
    lam = by(function(z) mean(z$lambda - z$true.lambda)/z$true.lambda[1]); th = by(function(z) mean(z$vartheta - z$true.vartheta)); ra = by(function(z) median(z$ratio)); ra = ra[!is.na(ra)]
    say("%s: %d fits, wrong sign of b in %d", k[1], nrow(S), sum(S$wrong)); say("  relative bias of lambda by case (%%): %s", paste(sprintf("%.1f", 100*lam), collapse = " "))
    say("  bias of vartheta by case: %s", paste(sprintf("%.3f", th), collapse = " "))
    say("  median |b_hat|/|b| in the skewed cases: %s; root mean squared norm of b_hat - b: %.2f", paste(sprintf("%.2f", ra), collapse = " "), sqrt(mean(S$err.b^2)))
    paste(k[1], if(k[3] == "pairwise") "500 obs., 1,202 pairs" else int(trunc(median(S$n.obs))), sprintf("%.1f", 100*max(abs(lam))), sprintf("%.3f", max(abs(th))),
          paste(unique(sprintf("%.2f", range(ra))), collapse = "--"), sprintf("%.4f", mean(S$theta.mae)), int(median(S$sec)), sep = " & ") })
writeLines(paste0(tab, " \\\\"), file.path(out.dir, "tab_sim_summary.tex")); writeLines(lines, file.path(out.dir, "sim_numbers.txt")); cat(tab, sep = "\n")
