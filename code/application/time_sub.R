## Seconds per evaluation of the Red Sea likelihoods on one core, at the BR and sBR (rank 7) estimates: spectral, block spectral,
## pairwise and, for comparison, a Vecchia approximation of the BR likelihood (4 neighbours). Medians over `reps` evaluations.
##   Rscript code/application/time_sub.R            -> results/redsea_checks/redsea_sub_gev_timing.rds
source("code/R/utils.R"); src(); source("code/R/br_full.R")
A = parse.args(list(data = "data/redsea_sub_gev.rds", k = 7, reps = 5, vec.reps = 2, pair.km = 50, fit.dir = "results/redsea_checks",
                    out = "results/redsea_checks/redsea_sub_gev_timing.rds"))
d = readRDS(A$data); loc = d$loc.km/d$loc.unit; D = ncol(d$Z); basis = d$bases.nl[[as.character(A$k)]]; K = ncol(basis)
ch = readRDS(file.path(A$fit.dir, "redsea_sub_gev_blocksize.rds"))$choice
Bs = tile.blocks(d$loc.km, ch$tile.km, overlap = ch$overlap); bd = block.data(d$Z, Bs, ch$u.block)
Dk = as.matrix(dist(d$loc.km)); P = which(upper.tri(Dk) & Dk <= A$pair.km, arr.ind = TRUE)
lls = list(spectral = make.ll(d$X/d$u, NULL, 1), block = make.ll.block(bd), pairwise = make.ll.pair(d$Z, P))
files = c(spectral = "redsea_sub_gev_k%d.rds", block = sprintf("redsea_sub_gev_block%g_u%g%s_k%%d.rds", ch$tile.km, ch$u.block, if(ch$overlap) "o" else ""),
          pairwise = sprintf("redsea_sub_gev_pairwise%g_k%%d.rds", A$pair.km))
tm = function(f, reps){ s = sapply(seq_len(reps), function(i){ t0 = proc.time()[3]; v = f(); stopifnot(all(is.finite(v))); proc.time()[3] - t0 }); median(s) }
out = list()
for(lik in names(lls)){ r = readRDS(file.path(A$fit.dir, sprintf(files[[lik]], A$k))); ll = lls[[lik]]
    qb = r$br$q[1:4]; qs = r$sbr$q[1:(4 + K)]
    f.br = function(){ G = vario.aniso(loc, qb[1], qb[2], qb[3], qb[4]); ll(G, rep(0, D)) }
    f.sbr = function(){ G = vario.aniso(loc, qs[1], qs[2], qs[3], qs[4]); xi = 1 + c(basis %*% qs[4 + 1:K]); ll(scale.vario(G, xi), xi) }
    out[[lik]] = c(br = tm(f.br, A$reps), sbr = tm(f.sbr, A$reps), n = r$n, evals.br = r$br$evals)
    logf("%s: one-core seconds per evaluation BR %.3f, sBR %.3f (n = %d)", lik, out[[lik]][["br"]], out[[lik]][["sbr"]], r$n) }
## Vecchia approximation, at the pairwise BR estimate
ord = order(Dk[which.min(colMeans(Dk)),])
nb = lapply(seq_len(D), function(k) if(k == 1) integer(0) else { p = ord[1:(k-1)]; p[order(Dk[ord[k], p])[seq_len(min(4, k - 1))]] })
ld = function(q, S){ G = vario.aniso(loc[S,,drop=FALSE], q[1], q[2], q[3], q[4]); br.ldens(d$Z[, S, drop = FALSE], outer(G[,1], G[1,], "+") - G + 1) }
qv = readRDS(file.path(A$fit.dir, sprintf(files[["pairwise"]], A$k)))$br$q[1:4]
f.vec = function() Reduce(`+`, lapply(seq_len(D), function(k){ S = c(ord[k], nb[[k]]); ld(qv, S) - if(length(nb[[k]])) ld(qv, nb[[k]]) else 0 }))
out$vecchia = c(br = tm(f.vec, A$vec.reps), sbr = NA, n = nrow(d$Z), evals.br = NA)
logf("vecchia: one-core seconds per evaluation BR %.2f", out$vecchia[["br"]])
res = list(per.eval = do.call(rbind, out), machine = Sys.info()[["machine"]], R = R.version.string, date = date()); saveRDS(res, A$out); print(res$per.eval)
