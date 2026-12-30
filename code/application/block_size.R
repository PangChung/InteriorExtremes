## Block size and threshold of the block spectral likelihood for the Red Sea data:
##   threshold   u = min(n/m.events, 1/p), so that a block has about m.events = 3 exceedances on average, or the 95% quantile of the
##               block mean when the sample is large enough (P{mean_B(Z) > u} is about 1/u on the unit Frechet scale);
##   blocks      windows of side 3 delta centred at every site, delta the median nearest-neighbour distance;
##   stability   fits at this choice, with windows of side 4 delta, and with threshold u/2 (delete-one-year jackknife SEs).
## Output: a list with the choice (read by run_app.R), the stability table and a report.
##   Rscript code/application/block_size.R "data='data/redsea_sub_gev.rds'" k=7 ncores=7 "fit.dir='results/redsea_checks'" "out='results/redsea_checks/redsea_sub_gev_blocksize.rds'"
source("code/R/utils.R"); src()
A = parse.args(list(data = "data/redsea.rds", k = 7, m.events = 3, p = 0.05, stability = TRUE, ncores = as.integer(Sys.getenv("PBS_NCPUS", "4")),
                    fit.dir = "results/app_block_size", out = ""))
d = readRDS(A$data); base = sub("\\.rds$", "", basename(A$data)); n = nrow(d$Z); loc = d$loc.km/d$loc.unit
if(!nzchar(A$out)) A$out = file.path("results/app_block", paste0(base, "_blocksize.rds")); dir.create(dirname(A$out), recursive = TRUE, showWarnings = FALSE)
Dk = as.matrix(dist(d$loc.km)); delta = median(apply(Dk + diag(Inf, nrow(Dk)), 1, min))
u = min(n/A$m.events, 1/A$p); u = if(u >= 10) round(u) else round(u, 1); tile = 10*round(3*delta/10)
report = character(0); say = function(...){ s = sprintf(...); report <<- c(report, s); cat(s, "\n", sep = "") }
Bs = tile.blocks(d$loc.km, tile, overlap = TRUE); bd = block.data(d$Z, Bs, u)
say("block size and threshold (code/application/block_size.R): %s, %d sites, n = %d years, delta = %.1f km", A$data, ncol(d$Z), n, delta)
say("threshold u = min(n/%g, 1/%g) = %g: the %.1f%% quantile of the block mean; block-events per block %.1f (expected n/u = %.1f), in %d of %d years",
    A$m.events, A$p, u, 100*(1 - 1/u), bd$n/length(bd$Bs), n/u, length(unique(bd$row)), n)
say("overlapping windows of 3 delta = %g km, one centred at every site: %d windows, median %g sites (%d-%d), %d of %d sites covered", tile, length(Bs), median(lengths(Bs)), min(lengths(Bs)), max(lengths(Bs)),
    length(unique(unlist(Bs))), ncol(d$Z))
choice = list(tile.km = tile, u.block = u, overlap = TRUE); tab = NULL
if(A$stability){
    basis = d$bases.nl[[as.character(A$k)]]; K = ncol(basis); ib = 4 + seq_len(K)
    pairs.lag = lapply(c(1.5, 3), function(h) which(upper.tri(Dk) & abs(Dk - h*delta) <= delta/4, arr.ind = TRUE))
    phi.of = function(q){ G = vario.aniso(loc, q[1], q[2], q[3], q[4]); xi = 1 + c(basis %*% q[ib])
        setNames(c(q[1]*d$loc.unit, q[2], sapply(pairs.lag, function(P) mean(theta.pairs(G, xi, P))), q[ib]), c("lambda.km", "vartheta", "theta.h1", "theta.h2", paste0("b", seq_len(K)))) }
    fit = function(h, uu){ f = file.path(A$fit.dir, sprintf("%s_block%g_u%go_k%d.rds", base, h, uu, A$k))
        if(!file.exists(f) || is.null(readRDS(f)$se)){ dir.create(A$fit.dir, recursive = TRUE, showWarnings = FALSE); lg = sub("\\.rds$", ".log", f)
            args = c("code/application/run_app.R", "app='redsea'", sprintf("data='%s'", A$data), sprintf("k=%d", A$k), sprintf("ncores=%d", A$ncores), sprintf("out.dir='%s'", A$fit.dir),
                     "lik='block'", sprintf("tile.km=%g", h), sprintf("u.block=%g", uu), "overlap=TRUE", "stage=c('br','sbr','limit','se')")
            if(system2("Rscript", shQuote(args), stdout = lg, stderr = lg) != 0) stop("code/application/run_app.R failed for windows of ", h, " km, u = ", uu, ": see ", lg) }
        r = readRDS(f); q = r$sbr$q[c(1:4, ib)]; P = t(sapply(r$se$jk, function(z) phi.of(z$sbr[c(1:4, ib)]))); se = sqrt((n - 1)/n*colSums(sweep(P, 2, colMeans(P))^2))
        e = phi.of(q); data.frame(fit = sprintf("%g km, u = %g", h, uu), events = r$n, years = r$ncl, t(sprintf(c("%.1f (%.1f)", "%.2f (%.2f)", "%.3f (%.3f)", "%.3f (%.3f)", rep("%.2f (%.2f)", K)), e, se)),
                                  check.names = FALSE) |> setNames(c("fit", "events", "years", names(e))) }
    tab = rbind(fit(tile, u), fit(10*round(4*delta/10), u), fit(tile, u/2))
    say("stability (sBR, rank %d; delete-one-year jackknife SEs; theta.h1, theta.h2: mean fitted extremal coefficient at lags %.0f and %.0f km):", A$k, 1.5*delta, 3*delta)
    for(s in capture.output(print(tab, row.names = FALSE))) say("  %s", s) }
saveRDS(list(settings = A, delta = delta, choice = choice, stability = tab, report = report), A$out)
logf("choice: overlapping windows of %g km, u = %g (written to %s)", tile, u, A$out)
