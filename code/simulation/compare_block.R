## Compare the block spectral fits (results/sim_nl_block) with the spectral and pairwise fits of the same data sets (results/sim_nl):
## attenuation, RMSE and sign errors of b, errors of lambda, vartheta and the extremal coefficients, and calibration of the sandwich
## standard errors of the block fits against the Monte Carlo spread. Writes results/sim_block_compare.{txt,rds}.
##   Rscript code/simulation/compare_block.R
source("code/R/utils.R"); source("code/R/model.R"); source("code/simulation/design.R")
A = parse.args(list(block.dir = "results/sim_nl_block", ref.dir = "results/sim_nl", out.prefix = "results/sim_block", min.reps = 10))
fs = list.files(A$block.dir, pattern = "^E[12]_.*\\.rds$", recursive = TRUE, full.names = TRUE); logf("%d block result files", length(fs))
rows = do.call(rbind, lapply(fs, function(f){ r = readRDS(f); g = file.path(A$ref.dir, r$exp, basename(f))
    if(!file.exists(g)) return(NULL); o = readRDS(g)
    if(!identical(o$info$n.exc.u30, r$info$n.exc.u30)) stop("different data in ", f, " and ", g)
    fl = c(o$fits[intersect(names(o$fits), c("spectral_u30", "spectral_u100", "pairwise"))], r$fits)
    do.call(rbind, lapply(names(fl), function(m){ e = fl[[m]]$est; t = r$truth; b0 = t[ib]; nb0 = sqrt(sum(b0^2))
        data.frame(exp = r$exp, case = r$case, rep = r$rep, method = m, n.obs = fl[[m]]$n.obs, lam = e[[1]]/t[[1]] - 1, vth = e[[2]] - t[[2]],
                   bratio = if(nb0 > 0) sqrt(sum(e[ib]^2))/nb0 else NA, wrong = if(nb0 > 0) sum(e[ib]*b0) < 0 else NA,
                   be2 = sum((e[ib] - b0)^2), bnorm = sqrt(sum(e[ib]^2)), thmae = fl[[m]]$theta.mae, sec = fl[[m]]$sec) })) }))
lv = c("spectral_u30", "spectral_u100", "pairwise", "block_u20", "block_u30", "block_u100", "block5_u30", "block5_u100"); rows$method = factor(rows$method, intersect(lv, unique(rows$method)))
summ = function(d) data.frame(fits = nrow(d), events = as.integer(median(d$n.obs)), lambda = sprintf("%+.0f%%", 100*median(d$lam)), vartheta = sprintf("%+.3f", median(d$vth)),
    b.ratio = if(all(is.na(d$bratio))) "-" else sprintf("%.2f", median(d$bratio)), b.rmse = sprintf("%.2f", sqrt(mean(d$be2))),
    wrong.sign = if(all(is.na(d$wrong))) "-" else as.character(sum(d$wrong)), median.b = sprintf("%.2f", median(d$bnorm)), theta.mae = sprintf("%.4f", median(d$thmae)),
    sec = sprintf("%.0f", median(d$sec)))
tab = function(d) if(!nrow(d)) "(no fits)" else do.call(rbind, by(d, droplevels(d$method), summ))
sink(paste0(A$out.prefix, "_compare.txt"), split = TRUE)
cat("Block spectral likelihood (overlapping windows: 3 x 3 block_u<u>, E2 also 5 x 5 block5_u<u>) against the full spectral and pairwise likelihoods,\n",
    "paired by replicate (same data).\n",
    "events: exceedances (spectral), block-events (block), pairs x days (pairwise); lambda: median relative error; b.ratio: median |b_hat|/|b|;\n",
    "median.b: median |b_hat| (the only b summary for b = 0); theta.mae: median extremal-coefficient MAE over 60 random pairs; sec: median fit time\n", sep = "")
cat("\n=== E1 (n = 500, lambda 3, vartheta 1)\n"); print(tab(rows[rows$exp == "E1",]))
d = rows[rows$exp == "E2" & !is.na(rows$bratio),]; cat("\n=== E2 (n = 2000), the 8 skewed cases pooled\n"); print(tab(d))
cat("\n=== E2, Brown-Resnick cases 1-4 (b = 0)\n"); print(tab(rows[rows$exp == "E2" & is.na(rows$bratio),]))
cat("\n=== E2 by case: median |b_hat|/|b| (median relative lambda error)\n")
bc = with(d, tapply(seq_len(nrow(d)), list(case, droplevels(method)), function(i) sprintf("%.2f (%+.0f%%)", median(d$bratio[i]), 100*median(d$lam[i]))))
print(cbind(truths[as.integer(rownames(bc)), c("lambda", "vartheta"), drop = FALSE], bcase = (as.integer(rownames(bc)) - 1) %/% 4 + 1, bc), quote = FALSE)

## paired differences of the block fits of a replicate: estimate and sandwich variance
pt = function(s, a, b){ ca = grep(paste0("^", a, ":"), names(s$phi)); cb = grep(paste0("^", b, ":"), names(s$phi)); if(!length(ca) || !length(cb) || is.null(s$cov)) return(NULL)
    dlt = s$phi[cb] - s$phi[ca]; v = diag(s$cov)[cb] + diag(s$cov)[ca] - 2*s$cov[cbind(cb, ca)]; tt = dlt/sqrt(pmax(v, 0)); m = length(tt)
    list(t = setNames(tt, sub(".*:", "", names(tt))), d = setNames(dlt, sub(".*:", "", names(tt))), v = setNames(v, sub(".*:", "", names(tt)))) }
cut = function(s, m) setNames(s$phi[grep(paste0("^", m, ":"), names(s$phi))], sub(".*:", "", grep(paste0("^", m, ":"), names(s$phi), value = TRUE)))
## root of the mean sandwich variance over the Monte Carlo variance, for the estimates and their paired differences (1 = calibrated)
C = do.call(rbind, lapply(fs, function(f){ r = readRDS(f); s = r$sandwich; if(is.null(s) || is.null(s$cov)) return(NULL)
    ms = s$methods; one = lapply(ms, function(m){ e = cut(s, m); data.frame(exp = r$exp, case = r$case, what = m, comp = names(e), est = e, var = diag(s$cov)[paste0(m, ":", names(e))]) })
    cmpl = list(c("block_u20", "block_u30"), c("block_u30", "block5_u30"), c("block_u100", "block5_u100"), c("block_u100", "block_u30"), c("block5_u100", "block5_u30"))
    two = lapply(cmpl, function(ab){ x = pt(s, ab[1], ab[2]); if(is.null(x)) return(NULL); data.frame(exp = r$exp, case = r$case, what = paste(ab[2], "-", ab[1]), comp = names(x$d), est = x$d, var = x$v) })
    do.call(rbind, c(one, two)) }))
if(!is.null(C) && nrow(C)){ cat("\n=== Sandwich calibration: sqrt(mean sandwich variance) / Monte Carlo sd, median over cases (E2) or E1\n")
    R = do.call(rbind, lapply(split(C, list(C$exp, C$case, C$what, C$comp), drop = TRUE), function(d) if(nrow(d) < max(A$min.reps, 2)) NULL else
        data.frame(exp = d$exp[1], case = d$case[1], what = d$what[1], comp = d$comp[1], ratio = sqrt(mean(d$var))/sd(d$est))))
    R$comp = factor(R$comp, unique(C$comp)); print(round(tapply(R$ratio, list(paste(R$exp, R$what), R$comp), median), 2)) }
sink(); saveRDS(rows, paste0(A$out.prefix, "_compare.rds"))
