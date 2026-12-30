## Tables and figures of the applications with an estimated mean loading.
source("code/R/utils.R"); source("code/R/model.R")
A = parse.args(list(in.dir = "results/legacy/app", out.prefix = "results/legacy/app"))
files = Sys.glob(file.path(A$in.dir, "*.rds")); files = files[!grepl("_search_|_profile_", files)]
num = function(x, k) mapply(function(v, d) if(is.na(v)) "--" else formatC(v, format = "f", digits = d), x, rep_len(k, length(x)))
## profile log-likelihood points (all chain files) plus the sBR maximum, sorted in xibar
prof = function(r){ pts = unlist(lapply(Sys.glob(file.path(A$in.dir, sprintf("%s_profile_*.rds", r$name))), function(pf) unlist(readRDS(pf), recursive = FALSE)), recursive = FALSE)
    if(!length(pts)) return(data.frame(xibar = numeric(0), ll = numeric(0)))
    P = rbind(data.frame(xibar = sapply(pts, `[[`, "xibar"), ll = -r$n*sapply(pts, `[[`, "value")), data.frame(xibar = sinh(r$sbr$q[length(r$sbr$q)]), ll = -r$n*r$sbr$value))
    P[order(P$xibar),] }
## the rank with the smallest sBR AIC per setting
info = do.call(rbind, lapply(files, function(f){ r = readRDS(f); if(is.null(r$aic)) return(NULL)
    data.frame(base = sub("_k[0-9]+$", "", r$name), name = r$name, k = r$k, aic = r$aic[["sBR"]], limit = r$aic[["limit"]], br = r$aic[["BR"]]) }))
best = if(is.null(info)) character(0) else sapply(split(info, info$base), function(z) z$name[which.min(z$aic)])
sink(paste0(A$out.prefix, "_tables.txt"), split = TRUE)
if(!is.null(info)) for(b in unique(info$base)){ z = info[info$base == b,]; z = z[order(z$k),]
    cat(sprintf("%% %s: AIC by TPRS rank k (sBR | limit): %s; BR %.1f\n", b, paste(sprintf("k=%d: %.1f | %.1f", z$k, z$aic, z$limit), collapse = ", "), z$br[1])) }
for(f in files){ r = readRDS(f); if(is.null(r$sbr)) next; K = r$K; dig = c(2, 3, 2, 3, rep(2, K), 2)
    cat(sprintf("\n%% ==== %s: n = %d (%d clusters), D = %d, TPRS rank k = %d%s ====\n", r$name, r$n, r$ncl, r$D, r$k, if(r$name %in% best) " (selected by AIC)" else ""))
    cat(sprintf("%% Model & n & lambda (km) & vartheta & zeta & m & %s & xibar & AIC\n", paste(paste0("b", 1:K), collapse = " & ")))
    for(m in c("br", "limit", "sbr")){ z = r[[m]]; if(is.null(z)) next
        cat(sprintf("%s & %d & %s & %s \\\\\n", c(br = "BR", limit = "sBR ($\\bar\\xi\\to\\infty$)", sbr = "sBR")[m], r$n,
                    paste(num(z$par, dig), collapse = " & "), if(is.null(r$aic)) "--" else sprintf("%.1f", r$aic[c(br = "BR", limit = "limit", sbr = "sBR")[m]])))
        if(!is.null(r$se)) cat(sprintf(" & & %s & \\\\\n", paste(paste0("(", num(r$se[[m]], dig), ")"), collapse = " & "))) }
    cat(sprintf("%% mean nll: BR %.6f, limit %.6f, sBR %.6f; log-lik gains over BR: limit %.2f, sBR %.2f%s\n", r$br$value, r$limit$value, r$sbr$value,
                r$n*(r$br$value - r$limit$value), r$n*(r$br$value - r$sbr$value), if(isTRUE(r$sbr$at.bound)) "; sBR level AT THE BOX EDGE" else ""))
    if(!is.null(r$se)) cat(sprintf("%% SE type: %s\n", r$se$type))
    if(!is.null(r$se$hessian)) for(m in c("br", "limit", "sbr")) cat(sprintf("%% Hessian-based SE, %s: %s\n", m, paste(num(r$se$hessian[[m]], dig), collapse = " & ")))
    if(r$n*(r$br$value - r$sbr$value) < 1) cat("% sBR log-lik gain over BR < 1: b and xibar are near-unidentified, their SEs are not meaningful\n")
    if(!is.null(r$theta)) cat(sprintf("%% extremal coefficients, mean |fitted - empirical| over 2000 pairs: %s\n", paste(sprintf("%s %.4f", names(r$theta$mae), r$theta$mae), collapse = ", ")))
    P = prof(r)
    if(nrow(P)) cat(sprintf("%% profile log-likelihood (relative to the sBR maximum) at xibar = %s\n", paste(sprintf("%g: %.2f", P$xibar, P$ll - max(P$ll)), collapse = ", "))) }
sink()

pdf(paste0(A$out.prefix, "_figures.pdf"), width = 10, height = 5.2)
for(f in files){ r = readRDS(f); if(is.null(r$sbr)) next
    P = prof(r)
    if(nrow(P)){ mx = max(P$ll); par(mfrow = c(1, 1), mar = c(4.5, 4.5, 3, 1))
        plot(asinh(P$xibar), P$ll - mx, type = "b", pch = 19, xaxt = "n", xlab = expression(bar(xi)~"(asinh scale)"), ylab = "profile log-likelihood",
             main = sprintf("%s: profile in the level (BR: %.1f, limit: %.1f)", r$name, -r$n*r$br$value - mx, -r$n*r$limit$value - mx))
        tk = c(-1000, -100, -10, -1, 0, 1, 10); axis(1, at = asinh(tk), labels = tk); abline(h = c(-r$n*r$br$value, -r$n*r$limit$value) - mx, lty = 2:3) }
    if(is.null(r$theta)) next
    d = readRDS(if(grepl("florida", r$name)) "data/florida.rds" else "data/redsea.rds"); lp = if(grepl("florida", r$name)) d$loc.km else d$lonlat; D = nrow(lp)
    h = median(apply(as.matrix(dist(lp)) + diag(Inf, D), 1, min)); ux = seq(min(lp[,1]), max(lp[,1]), length.out = 150); uy = seq(min(lp[,2]), max(lp[,2]), length.out = 150)
    nodes = as.matrix(expand.grid(ux, uy)); Dm = sqrt(outer(nodes[,1], lp[,1], "-")^2 + outer(nodes[,2], lp[,2], "-")^2); Wk = exp(-(Dm/h)^2); inside = apply(Dm, 1, min) < 1.5*h
    to.mat = function(z){ v = c(Wk %*% z)/rowSums(Wk); v[!inside] = NA; matrix(v, length(ux)) }    # kernel smoothing onto a regular grid
    pal = hcl.colors(60, "YlOrRd", rev = TRUE); lev = c(1.2, 1.4, 1.6, 1.7, 1.8, 1.9); par(mfrow = c(1, length(r$theta$ref.sites)), mar = c(4, 4, 3, 1))
    for(k in seq_along(r$theta$ref.sites)){ m = r$theta$maps[[k]]; j = r$theta$ref.sites[k]
        plot(lp, col = pal[pmax(1, ceiling((pmin(pmax(m[,"emp"], 1), 2) - 1)*60))], pch = 15, cex = if(D < 600) 1.5 else 0.6, asp = 1, xlab = "", ylab = "", main = sprintf("%s, reference %d", r$name, k))
        for(mm in c("BR", "sBR", "limit")) contour(ux, uy, to.mat(m[,mm]), levels = lev, add = TRUE, lty = c(BR = 1, sBR = 2, limit = 3)[mm], drawlabels = mm == "BR", labcex = 0.6)
        points(lp[j,,drop=FALSE], pch = 4, cex = 1.5, lwd = 2) } }
dev.off(); logf("written %s_{tables.txt, figures.pdf}", A$out.prefix)
