## Florida, p = 1: split the profile likelihood and standard errors over several jobs (par_florida_p1.sh).
source("code/R/utils.R")
A = parse.args(list(mode = "dispatch", app.dir = "results/legacy/app", par = "results/legacy/par", out.dir = "results/legacy/app_final",
                    grid = c(-1000, -400, -100, -40, -20, -10, -6, -4, -3, -2, -1, -0.5, 0, 0.5, 1, 2, 3, 4, 6, 10)))   # as in code/application/run_app.R
rd = function(f) if(file.exists(f)) readRDS(f) else NULL
pf = function(...) file.path(A$par, ...)
s = rd(pf("k12_sbr", "florida_p1_k12.rds")); l = rd(pf("k12_limit", "florida_p1_k12.rds"))
if(is.null(s$sbr) || is.null(l$limit)){ message("k = 12 sBR or limit fit not finished"); quit(save = "no", status = 2) }
r12 = s; r12$limit = l$limit; n = r12$n
r12$aic = c(BR = 2*n*r12$br$value + 2*4, limit = 2*n*r12$limit$value + 2*(4 + r12$K), sBR = 2*n*r12$sbr$value + 2*(5 + r12$K))
F = list(`12` = r12); for(k in c(3, 5, 8)){ r = rd(file.path(A$app.dir, sprintf("florida_p1_k%d.rds", k))); if(!is.null(r$sbr)) F[[as.character(k)]] = r }
aic = sapply(F, function(r) 2*r$n*r$sbr$value + 2*(5 + r$K)); k = as.integer(names(aic)[which.min(aic)]); best = F[[as.character(k)]]
c.hat = sinh(best$sbr$q[length(best$sbr$q)]); nm = sprintf("florida_p1_k%d.rds", k)
message(sprintf("sBR AIC by rank: %s -> k = %d, xibar = %.3f", paste(sprintf("%s: %.1f", names(aic), aic), collapse = ", "), k, c.hat))

if(A$mode == "dispatch"){
    dir.create(pf("merged"), showWarnings = FALSE); saveRDS(r12, pf("merged", "florida_p1_k12.rds"))
    for(i in seq_along(A$grid)){ x = A$grid[i]; if(x == c.hat) next; od = pf(sprintf("prof_%02d", i))
        dir.create(od, showWarnings = FALSE); if(!file.exists(file.path(od, nm))) saveRDS(best, file.path(od, nm))
        cat(sprintf("profile %02d %d %g %s %s\n", i, k, x, if(x > c.hat) "up" else "down", od)) }
    if(is.null(best$limit)) message(sprintf("k = %d limit fit not finished in %s: SE + theta not submitted; rerun dispatch when it is", k, A$app.dir)) else {
        od = pf("se"); dir.create(od, showWarnings = FALSE); if(!file.exists(file.path(od, nm))) saveRDS(best, file.path(od, nm))
        cat(sprintf("se 00 %d NA NA %s\n", k, od)) }
}

if(A$mode == "merge"){
    dir.create(A$out.dir, showWarnings = FALSE)
    keep = Sys.glob(file.path(A$app.dir, "*.rds")); file.copy(keep[!grepl("^florida_p1_", basename(keep))], A$out.dir, overwrite = TRUE)
    se = rd(pf("se", nm))
    for(kk in names(F)){ r = F[[kk]]; if(kk == k && !is.null(se)){ r$se = se$se; r$theta = se$theta }
        saveRDS(r, file.path(A$out.dir, sprintf("florida_p1_k%s.rds", kk))) }
    pts = Sys.glob(pf("prof_*", sprintf("florida_p1_k%d_profile_*.rds", k)))       # one point per file; collect_app.R reads them all
    for(f in pts) file.copy(f, file.path(A$out.dir, sprintf("florida_p1_k%d_profile_%s_%s", k, basename(dirname(f)), sub(".*_profile_", "", basename(f)))), overwrite = TRUE)
    message(sprintf("%s: %d of %d profile points; SE + theta %s", A$out.dir, length(pts), sum(A$grid != c.hat), if(is.null(se$se)) "MISSING" else "done"))
}
