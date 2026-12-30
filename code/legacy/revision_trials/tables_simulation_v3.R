## Tables of the simulation study with linear terms in the loading basis and an estimated mean loading.
E = read.csv("results/legacy/sim_v3_estimates.csv")
dir.create("results/legacy/manuscript", showWarnings = FALSE)
pn = c("lambda", "vartheta", "b1", "b2", "b3", "b4", "xibar"); bn = paste0("b", 1:4)
E$setting = with(E, ifelse(exp == "E3", paste0("E3_r", ifelse(p == 1, 0, 3)), exp))      # r_1 = r_0 (normalised mean)
for(j in pn) E[[paste0("err.", j)]] = E[[j]] - E[[paste0("true.", j)]]
out = file("results/legacy/manuscript/sim_numbers.txt", "w"); say = function(...) writeLines(sprintf(...), out)
sub = function(st, m) E[E$setting == st & E$method == m,]
say("Counts: %s", paste(sprintf("%s/%s %d", E$setting, E$method, 1)[!duplicated(paste(E$setting, E$method))], collapse = "; "))
say("rows per setting/method: %s", paste(capture.output(print(table(paste(E$setting, E$method)))), collapse = " "))

## per setting/method/case summaries
case.sum = function(S){ do.call(rbind, lapply(split(S, S$case), function(Sc){
    data.frame(case = Sc$case[1], n = nrow(Sc), med.events = median(Sc$n.obs),
               lam.relbias = mean(Sc$err.lambda)/Sc$true.lambda[1], lam.relsd = sd(Sc$lambda)/Sc$true.lambda[1],
               lam.bias = mean(Sc$err.lambda), th.bias = mean(Sc$err.vartheta), th.sd = sd(Sc$vartheta),
               b.maxabsbias = max(abs(sapply(bn, function(j) mean(Sc[[paste0("err.", j)]])))),
               b.meansd = mean(sapply(bn, function(j) sd(Sc[[j]]))),
               b2.bias = mean(Sc$err.b2), xi.mederr = median(Sc$err.xibar), xi.iqr = IQR(Sc$xibar),
               xi.out3 = sum(abs(Sc$xibar) > 3), xi.out10 = sum(abs(Sc$xibar) > 10), mae = mean(Sc$theta.mae),
               sec = median(Sc$sec)) })) }
settings = list(c("E1", "spectral_u30"), c("E1", "pairwise"), c("E2", "spectral_u30"), c("E2", "spectral_u100"),
                c("E3_r0", "spectral"), c("E3_r0", "score"), c("E3_r3", "spectral"), c("E3_r3", "score"))
CS = lapply(settings, function(s) case.sum(sub(s[1], s[2]))); names(CS) = sapply(settings, paste, collapse = "/")

say("\n== Per setting (all cases pooled) ==")
for(k in seq_along(settings)){ S = sub(settings[[k]][1], settings[[k]][2]); C = CS[[k]]
    say("%-22s fits %d; events median %g (range %g-%g); median sec %.0f; theta-MAE mean %.4f; xibar outside [-3,3] %d, |xibar|>10 %d; at.bound %d; xibar range [%.2f, %.2f]",
        names(CS)[k], nrow(S), median(S$n.obs), min(S$n.obs), max(S$n.obs), median(S$sec), mean(S$theta.mae),
        sum(abs(S$xibar) > 3), sum(abs(S$xibar) > 10), sum(S$at.bound), min(S$xibar), max(S$xibar))
    say("    lambda rel. bias %.1f%% to %.1f%% (max |.| %.1f%%); rel. sd %.1f%%-%.1f%% (mean %.1f%%); sd lambda %.2f-%.2f",
        100*min(C$lam.relbias), 100*max(C$lam.relbias), 100*max(abs(C$lam.relbias)), 100*min(C$lam.relsd), 100*max(C$lam.relsd), 100*mean(C$lam.relsd),
        min(C$lam.relsd*sapply(split(S$true.lambda, S$case), `[`, 1)), max(C$lam.relsd*sapply(split(S$true.lambda, S$case), `[`, 1)))
    say("    vartheta bias %.3f to %.3f; b max|bias| %.3f (b2 bias %.3f to %.3f, max in case %d); xibar median error %.2f to %.2f",
        min(C$th.bias), max(C$th.bias), max(C$b.maxabsbias), min(C$b2.bias), max(C$b2.bias), C$case[which.max(C$b2.bias)], min(C$xi.mederr), max(C$xi.mederr)) }

say("\n== E1 (single case) ==")
for(m in c("spectral_u30", "pairwise")){ S = sub("E1", m)
    say("%s: %s", m, paste(sprintf("%s bias %.3f (%.0f%% of truth)", pn[-7], sapply(pn[-7], function(j) mean(S[[paste0("err.", j)]])),
                                     100*sapply(pn[-7], function(j) mean(S[[paste0("err.", j)]])/S[[paste0("true.", j)]][1])), collapse = "; "))
    say("   max |bias| over parameters except xibar: %.4f; xibar median error %.3f", max(abs(sapply(pn[-7], function(j) mean(S[[paste0("err.", j)]])))), median(S$err.xibar)) }
s1 = median(sub("E1", "spectral_u30")$sec); s2 = median(sub("E1", "pairwise")$sec)
say("E1 median sec spectral %.1f, pairwise %.1f, ratio %.0f", s1, s2, s2/s1)
say("E1 xibar outside [-3,3]: spectral %d, pairwise %d (of 300)", sum(abs(sub("E1", "spectral_u30")$xibar) > 3), sum(abs(sub("E1", "pairwise")$xibar) > 3))

say("\n== E2: per case b2 bias and lambda rel. bias ==")
for(m in c("spectral_u30", "spectral_u100")){ C = CS[[paste0("E2/", m)]]
    say("%s: b2 bias %s", m, paste(sprintf("%d:%.2f", C$case, C$b2.bias), collapse = " "))
    say("%s: lambda rel bias %% %s", m, paste(sprintf("%d:%.1f", C$case, 100*C$lam.relbias), collapse = " "))
    say("%s: xibar outside [-3,3] per case %s", m, paste(sprintf("%d:%d", C$case, C$xi.out3), collapse = " ")) }
say("E2 loading sd of the non-zero b: %s", paste(sprintf("%.3f", c(sqrt(sum(c(-0.2,-0.4,0.3,0.2)^2)), sqrt(sum(c(-0.3,0.3,-0.2,0.3)^2)))), collapse = ", "))

say("\n== E3 ==")
for(r in c("r0", "r3")){ Sp = sub(paste0("E3_", r), "spectral"); Ss = sub(paste0("E3_", r), "score")
    say("%s: spectral events always %s; score events always %s", r, paste(unique(Sp$n.obs), collapse = ","), paste(unique(Ss$n.obs), collapse = ","))
    say("%s spectral: max|bias| lambda %.3f, vartheta %.4f, b %.4f", r, max(abs(CS[[paste0("E3_", r, "/spectral")]]$lam.bias)),
        max(abs(CS[[paste0("E3_", r, "/spectral")]]$th.bias)), max(CS[[paste0("E3_", r, "/spectral")]]$b.maxabsbias))
    say("%s score:    max|bias| lambda %.3f, vartheta %.4f, b %.4f", r, max(abs(CS[[paste0("E3_", r, "/score")]]$lam.bias)),
        max(abs(CS[[paste0("E3_", r, "/score")]]$th.bias)), max(CS[[paste0("E3_", r, "/score")]]$b.maxabsbias))
    rat = sapply(pn, function(j) sapply(1:12, function(cs) IQR(Ss[[j]][Ss$case == cs])/IQR(Sp[[j]][Sp$case == cs])))
    say("%s IQR ratio score/spectral per parameter (min-max over cases): %s", r, paste(sprintf("%s %.2f-%.2f", pn, apply(rat, 2, min), apply(rat, 2, max)), collapse = "; "))
    say("%s IQR ratio for lambda, vartheta, b pooled: %.2f-%.2f", r, min(rat[, 1:6]), max(rat[, 1:6]))
    say("%s |xibar|>3: spectral %d, score %d; |xibar|>10: spectral %d, score %d (of %d); max |xibar| score %.1f, spectral %.2f", r,
        sum(abs(Sp$xibar) > 3), sum(abs(Ss$xibar) > 3), sum(abs(Sp$xibar) > 10), sum(abs(Ss$xibar) > 10), nrow(Ss), max(abs(Ss$xibar)), max(abs(Sp$xibar)))
    say("%s theta-MAE mean spectral %.4f, score %.4f; median sec spectral %.1f, score %.1f", r, mean(Sp$theta.mae), mean(Ss$theta.mae), median(Sp$sec), median(Ss$sec))
    say("%s xibar outside [-3,3] per case, score: %s", r, paste(sprintf("%d:%d", 1:12, sapply(1:12, function(cs) sum(abs(Ss$xibar[Ss$case == cs]) > 3))), collapse = " "))
    say("%s xibar outside [-3,3] per case, spectral: %s", r, paste(sprintf("%d:%d", 1:12, sapply(1:12, function(cs) sum(abs(Sp$xibar[Sp$case == cs]) > 3))), collapse = " ")) }
say("E3 median sec spectral pooled over r0, r3: %.1f", median(E$sec[E$exp == "E3" & E$method == "spectral"]))
say("\nAny xibar estimate at the box edge (|xibar| >= 999): %d; overall max |xibar| %.1f (%s)", sum(abs(E$xibar) >= 999), max(abs(E$xibar)),
    paste(E$setting[which.max(abs(E$xibar))], E$method[which.max(abs(E$xibar))]))
say("max |xibar| E1 pairwise %.1f, E1 spectral %.1f", max(abs(sub("E1", "pairwise")$xibar)), max(abs(sub("E1", "spectral_u30")$xibar)))
close(out)

## ---- supplementary table: one row per setting/method ----
lab = c("E1, spectral ($u=30$)", "E1, pairwise", "E2, spectral ($u=30$)", "E2, spectral ($u=100$)",
        "E3, $r_0$, spectral", "E3, $r_0$, score", "E3, $r_3$, spectral", "E3, $r_3$, score")
fmt.int = function(x) formatC(x, format = "d", big.mark = ",")
f2 = function(x) base::sub("^-(0\\.0+)$", "\\1", sprintf("%.2f", x))     # no negative zero
rows = sapply(seq_along(settings), function(k){ S = sub(settings[[k]][1], settings[[k]][2]); C = CS[[k]]
    ev = if(settings[[k]][2] == "pairwise") "500 obs., 1,202 pairs" else fmt.int(as.integer(median(S$n.obs)))
    xiq = mean(C$xi.iqr)
    paste(lab[k], ev, sprintf("%.1f", 100*max(abs(C$lam.relbias))), sprintf("%.1f", 100*mean(C$lam.relsd)),
          sprintf("%.3f", max(abs(C$th.bias))), sprintf("%.3f", mean(C$th.sd)),
          sprintf("%.3f", max(C$b.maxabsbias)), sprintf("%.3f", mean(C$b.meansd)),
          f2(median(S$err.xibar)), sprintf("%.2f", xiq), sum(abs(S$xibar) > 3),
          sprintf("%.4f", mean(S$theta.mae)), fmt.int(as.integer(round(median(S$sec)))), sep = " & ") })
writeLines(c("% generated by code/simulation/tables_manuscript.R",
             paste0(rows, " \\\\")), "results/legacy/manuscript/tab_sim_summary.tex")
cat(readLines("results/legacy/manuscript/sim_numbers.txt"), sep = "\n"); cat(readLines("results/legacy/manuscript/tab_sim_summary.tex"), sep = "\n")
