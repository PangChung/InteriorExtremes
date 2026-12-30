## Numbers quoted in Section 5.2 and Supplement G.1, and the supplementary summary table of the simulation study, from
## results/sim_estimates.csv.gz. Writes results/tables_simulation/{sim_numbers.txt, tab_sim_summary.tex}.
##   Rscript code/simulation/tables_simulation.R
## A sign flip is a fit with cos(b_hat, b) < 0 (b != 0 only).
E = read.csv("results/sim_estimates.csv.gz"); SI = readRDS("data/sim_inputs.rds")
out.dir = "results/tables_simulation"; dir.create(out.dir, showWarnings = FALSE)
pn = c("lambda", "vartheta", "b1", "b2", "b3", "b4"); bn = paste0("b", 1:4)
E$setting = with(E, ifelse(exp == "E3", paste0("E3_r", ifelse(p == 1, 0, 3)), exp))      # r_1 = r_0 (normalised mean)
for(j in pn) E[[paste0("err.", j)]] = E[[j]] - E[[paste0("true.", j)]]
B = as.matrix(E[, bn]); Bt = as.matrix(E[, paste0("true.", bn)]); nt = sqrt(rowSums(Bt^2))
E$bnorm.ratio = ifelse(nt > 0, sqrt(rowSums(B^2))/nt, NA); E$cos = ifelse(nt > 0, rowSums(B*Bt)/(sqrt(rowSums(B^2))*nt), NA); E$flip = !is.na(E$cos) & E$cos < 0
out = file(file.path(out.dir, "sim_numbers.txt"), "w"); say = function(...) writeLines(sprintf(...), out)
sub = function(st, m) E[E$setting == st & E$method == m,]
say("rows per setting/method: %s", paste(capture.output(print(table(paste(E$setting, E$method)))), collapse = " "))

## true loadings xi = 1 + K b of the three b cases (rank-7 non-linear basis on the 15 x 15 grid)
bset = unique(Bt)
for(i in seq_len(nrow(bset))){ xi = 1 + c(SI$K.nl %*% bset[i,]); dd = abs(outer(xi, xi, "-"))
    say("b case %d (%s): sd(xi) %.2f, xi range [%.2f, %.2f], %.0f%% of sites with xi < 0, max |xi_i - xi_j| %.2f", i, paste(bset[i,], collapse = ","),
        sqrt(sum(bset[i,]^2)), min(xi), max(xi), 100*mean(xi < 0), max(dd)) }

case.sum = function(S){ do.call(rbind, lapply(split(S, S$case), function(Sc){
    data.frame(case = Sc$case[1], n = nrow(Sc), med.events = median(Sc$n.obs), b0 = Sc$true.b1[1] == 0,
               lam.relbias = mean(Sc$err.lambda)/Sc$true.lambda[1], lam.relsd = sd(Sc$lambda)/Sc$true.lambda[1],
               th.bias = mean(Sc$err.vartheta), th.sd = sd(Sc$vartheta),
               b.maxabsbias = max(abs(sapply(bn, function(j) mean(Sc[[paste0("err.", j)]])))), b.meansd = mean(sapply(bn, function(j) sd(Sc[[j]]))),
               b.maxabsmed = max(abs(sapply(bn, function(j) median(Sc[[paste0("err.", j)]])))), b.meaniqr = mean(sapply(bn, function(j) IQR(Sc[[j]]))),
               ratio = median(Sc$bnorm.ratio), cos = median(Sc$cos), flips = sum(Sc$flip), mae = mean(Sc$theta.mae), sec = median(Sc$sec)) })) }
settings = list(c("E1", "spectral_u30"), c("E1", "pairwise"), c("E1", "block_u20"), c("E1", "block_u30"), c("E2", "spectral_u30"), c("E2", "spectral_u100"),
                c("E2", "block_u20"), c("E2", "block_u30"), c("E2", "block_u100"), c("E2", "block5_u30"), c("E2", "block5_u100"), c("E3_r0", "spectral"), c("E3_r0", "score"), c("E3_r3", "spectral"), c("E3_r3", "score"))
CS = lapply(settings, function(s) case.sum(sub(s[1], s[2]))); names(CS) = sapply(settings, paste, collapse = "/")

say("\n== Per setting (all cases pooled) ==")
for(k in seq_along(settings)){ S = sub(settings[[k]][1], settings[[k]][2]); C = CS[[k]]; Cb = C[!C$b0,]
    say("%-22s fits %d; events median %g (range %g-%g); median sec %.1f; theta-MAE mean %.4f; flips %d of %d", names(CS)[k], nrow(S),
        median(S$n.obs), min(S$n.obs), max(S$n.obs), median(S$sec), mean(S$theta.mae), sum(S$flip), sum(!is.na(S$cos)))
    say("    lambda rel. bias %.1f%% to %.1f%%; rel. sd %.1f%%-%.1f%%; vartheta bias %.3f to %.3f; b max|bias| %.3f; b max|median error| %.3f; mean IQR %.3f",
        100*min(C$lam.relbias), 100*max(C$lam.relbias), 100*min(C$lam.relsd), 100*max(C$lam.relsd), min(C$th.bias), max(C$th.bias),
        max(C$b.maxabsbias), max(C$b.maxabsmed), mean(C$b.meaniqr))
    if(nrow(Cb)) say("    b != 0: median ||b_hat||/||b|| %.2f to %.2f; median cos %.4f to %.4f", min(Cb$ratio), max(Cb$ratio), min(Cb$cos), max(Cb$cos)) }

say("\n== E1 (single case: lambda 3, vartheta 1, b = (%s)) ==", paste(unlist(sub("E1", "pairwise")[1, paste0("true.", bn)]), collapse = ","))
for(m in intersect(c("spectral_u30", "pairwise", "block_u20", "block_u30"), unique(E$method[E$exp == "E1"]))){ S = sub("E1", m)
    say("%s: %s", m, paste(sprintf("%s bias %.3f (%.0f%% of |truth|)", pn, sapply(pn, function(j) mean(S[[paste0("err.", j)]])),
                                     100*sapply(pn, function(j) mean(S[[paste0("err.", j)]])/abs(S[[paste0("true.", j)]][1]))), collapse = "; "))
    say("   median ||b_hat||/||b|| %.2f, median cos %.3f, flips %d; theta-MAE mean %.4f; median events %g", median(S$bnorm.ratio), median(S$cos), sum(S$flip),
        mean(S$theta.mae), median(S$n.obs))
    say("   b RMSE %.3f; lambda rel. bias %.1f%%; vartheta bias %.3f; median sec %.1f", sqrt(mean(rowSums(as.matrix(S[, paste0("err.", bn)])^2))),
        100*mean(S$err.lambda)/S$true.lambda[1], mean(S$err.vartheta), median(S$sec)) }
s1 = median(sub("E1", "spectral_u30")$sec); s2 = median(sub("E1", "pairwise")$sec)
say("E1 median sec spectral %.1f, pairwise %.1f, ratio %.0f", s1, s2, s2/s1)
for(m in intersect(c("block_u20", "block_u30"), unique(E$method))) say("E1 median sec %s %.1f; pairwise/%s ratio %.0f", m, median(sub("E1", m)$sec), m, s2/median(sub("E1", m)$sec))

say("\n== E2: per case ==")
for(m in intersect(c("spectral_u30", "spectral_u100", "block_u20", "block_u30", "block_u100", "block5_u30", "block5_u100"), unique(E$method[E$exp == "E2"]))){ C = CS[[paste0("E2/", m)]]
    say("%s: lambda rel bias %% %s", m, paste(sprintf("%d:%.1f", C$case, 100*C$lam.relbias), collapse = " "))
    say("%s: vartheta bias %s", m, paste(sprintf("%d:%.3f", C$case, C$th.bias), collapse = " "))
    say("%s: median ||b_hat||/||b|| %s", m, paste(sprintf("%d:%.2f", C$case[!C$b0], C$ratio[!C$b0]), collapse = " "))
    say("%s: median cos %s", m, paste(sprintf("%d:%.3f", C$case[!C$b0], C$cos[!C$b0]), collapse = " "))
    say("%s: b0 cases max|b bias| %.3f, mean sd %.3f", m, max(C$b.maxabsbias[C$b0]), mean(C$b.meansd[C$b0]))
    say("%s: theta-MAE %s", m, paste(sprintf("%d:%.3f", C$case, C$mae), collapse = " "))
    say("%s: skewed cases theta-MAE mean %.4f, BR cases %.4f; skewed lambda rel bias %.1f%% to %.1f%%; median sec %.1f, median events %g", m, mean(C$mae[!C$b0]), mean(C$mae[C$b0]),
        100*min(C$lam.relbias[!C$b0]), 100*max(C$lam.relbias[!C$b0]), median(sub("E2", m)$sec), median(sub("E2", m)$n.obs)) }

if(any(E$exp == "E3")) say("\n== E3 ==")
for(r in if(any(E$exp == "E3")) c("r0", "r3")){ Cp = CS[[paste0("E3_", r, "/spectral")]]; Cs = CS[[paste0("E3_", r, "/score")]]
    Sp = sub(paste0("E3_", r), "spectral"); Ss = sub(paste0("E3_", r), "score")
    say("%s spectral: max|bias| lambda %.3f (rel %.1f%%), vartheta %.4f, b %.4f; flips %d", r, max(abs(Cp$lam.relbias*c(5,10)[1 + (Cp$case %% 2 == 0)])), 100*max(abs(Cp$lam.relbias)),
        max(abs(Cp$th.bias)), max(Cp$b.maxabsbias), sum(Sp$flip))
    say("%s score:    max|bias| lambda %.3f (rel %.1f%%), vartheta %.4f, b %.4f; flips %d", r, max(abs(Cs$lam.relbias*c(5,10)[1 + (Cs$case %% 2 == 0)])), 100*max(abs(Cs$lam.relbias)),
        max(abs(Cs$th.bias)), max(Cs$b.maxabsbias), sum(Ss$flip))
    rmse = function(S, j) sapply(1:12, function(cs){ e = S[[paste0("err.", j)]][S$case == cs]; sqrt(mean(e^2)) })
    rat = sapply(pn, function(j) rmse(Ss, j)/rmse(Sp, j))
    say("%s RMSE ratio score/spectral (min-max over cases): %s", r, paste(sprintf("%s %.2f-%.2f", pn, apply(rat, 2, min), apply(rat, 2, max)), collapse = "; "))
    say("%s median ||b_hat||/||b|| spectral %.3f-%.3f, score %.3f-%.3f; median cos spectral >= %.4f, score >= %.4f", r,
        min(Cp$ratio, na.rm = TRUE), max(Cp$ratio, na.rm = TRUE), min(Cs$ratio, na.rm = TRUE), max(Cs$ratio, na.rm = TRUE), min(Cp$cos, na.rm = TRUE), min(Cs$cos, na.rm = TRUE))
    say("%s theta-MAE mean spectral %.4f, score %.4f; median sec spectral %.1f, score %.1f", r, mean(Sp$theta.mae), mean(Ss$theta.mae), median(Sp$sec), median(Ss$sec)) }
close(out)

## ---- supplementary table: one row per setting/method ----
lab = c("E1, spectral ($u=30$)", "E1, pairwise", "E1, block ($u=20$)", "E1, block ($u=30$)", "E2, spectral ($u=30$)", "E2, spectral ($u=100$)",
        "E2, block ($u=20$)", "E2, block ($u=30$)", "E2, block ($u=100$)", "E2, block $5\\times5$ ($u=30$)", "E2, block $5\\times5$ ($u=100$)",
        "E3, $r_0$, spectral", "E3, $r_0$, score", "E3, $r_3$, spectral", "E3, $r_3$, score")
fmt.int = function(x) formatC(x, format = "d", big.mark = ",")
rows = sapply(seq_along(settings), function(k){ S = sub(settings[[k]][1], settings[[k]][2]); C = CS[[k]]; Cb = C[!C$b0,]
    ev = if(settings[[k]][2] == "pairwise") "500 obs., 1,202 pairs" else fmt.int(as.integer(median(S$n.obs)))
    paste(lab[k], ev, sprintf("%.1f", 100*max(abs(C$lam.relbias))), sprintf("%.1f", 100*mean(C$lam.relsd)),
          sprintf("%.3f", max(abs(C$th.bias))), sprintf("%.3f", mean(C$th.sd)), sprintf("%.3f", max(C$b.maxabsmed)), sprintf("%.3f", mean(C$b.meaniqr)),
          sprintf("%.2f--%.2f", min(Cb$ratio), max(Cb$ratio)), sprintf("%d", sum(S$flip)), sprintf("%.4f", mean(S$theta.mae)),
          fmt.int(as.integer(round(median(S$sec)))), sep = " & ") })
writeLines(c("% generated by code/simulation/tables_simulation.R", paste0(rows, " \\\\")), file.path(out.dir, "tab_sim_summary.tex"))
cat(readLines(file.path(out.dir, "sim_numbers.txt")), sep = "\n"); cat(readLines(file.path(out.dir, "tab_sim_summary.tex")), sep = "\n")
