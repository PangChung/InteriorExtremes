## Maps of the extremal coefficients for every reference site.
suppressMessages({ library(sf); library(ggplot2); library(isoband) })
has.ggmap = requireNamespace("ggmap", quietly = TRUE); if(has.ggmap) suppressMessages(library(ggmap))
## EXTCOEF_SET=shape: the spline-shape fits of code/legacy/revision_trials/extcoef_shape.R (results/legacy/extcoef_shape; Florida 40 km bumps, Red Sea k = 20), figures in figures/legacy/shape
## EXTCOEF_SET=final: mean(xi) = 1 fits (results/extcoef_fitted; Florida thin-plate rank 14, Red Sea graph-Laplacian k = 20), figures in figures/legacy/final
a = commandArgs(TRUE); mode = a[1]; set = Sys.getenv("EXTCOEF_SET"); shape = set %in% c("shape", "final"); in.dir = switch(set, shape = "results/legacy/extcoef_shape", final = "results/extcoef_fitted", "results/legacy/extcoef_allrefs"); src.dir = "data"
fl.sfx = switch(set, shape = "_k40", final = "_k14", ""); rs.k = if(shape) "k20" else "k5"
fits = c(paste0(c("florida_p1", "florida_p10", "florida_pInf"), fl.sfx), paste0(c("redsea_sub_gev_", "redsea_sub_gev_block60_u10o_", "redsea_sub_gev_pairwise50_"), rs.k))
fits = fits[file.exists(file.path(in.dir, paste0(fits, ".rds")))]
brks = c(1.2, 1.5, 1.7, 1.75, 1.8, 1.85, 1.9, 1.95)

### Florida geometry (code/legacy/revision_trials/plot_applications_v3.R) ###
gf = file.path("results/legacy/extcoef_allrefs", "florida_geom.rds")
if(!file.exists(gf)){ d = readRDS("data/florida.rds")
    e = new.env(); load("data/raw/application_florida.RData", e); ids = as.numeric(sub("P", "", names(e$tmp)[-1])); rm(e); invisible(gc())
    grid.sf = read_sf(file.path(src.dir, "Florida/DOPGrid/DOPGrid.shp"))
    xy = suppressWarnings(st_coordinates(st_centroid(grid.sf)))[match(ids, grid.sf$PIXEL), 1:2]
    phi = atan2(14, 1858); Rm = matrix(c(cos(phi), sin(phi), -sin(phi), cos(phi)), 2); xr = xy %*% t(Rm); xr.min = apply(xr, 2, min)
    col = round((xr[,1] - xr.min[1])/1888); row = round((xr[,2] - xr.min[2])/1991); b = 3
    key = paste(col %/% b, row %/% b); tb = table(key); keep.key = names(tb)[tb >= b*b/2]; stopifnot(length(keep.key) == nrow(d$loc.km))
    saveRDS(list(bc = as.integer(sapply(strsplit(keep.key, " "), `[`, 1)), br = as.integer(sapply(strsplit(keep.key, " "), `[`, 2)),
                 Rm = Rm, xr.min = xr.min, b = b, crs = st_crs(grid.sf)), gf) }
G = readRDS(gf); bc = G$bc; br = G$br
idx2lonlat = function(i, j){ rot = cbind(G$xr.min[1] + 1888*(G$b*i + (G$b - 1)/2), G$xr.min[2] + 1991*(G$b*j + (G$b - 1)/2)); utm = rot %*% G$Rm
    st_coordinates(st_transform(st_as_sf(data.frame(x = utm[,1], y = utm[,2]), coords = c("x", "y"), crs = G$crs), 4326)) }
corners = rbind(c(-0.5, -0.5), c(0.5, -0.5), c(0.5, 0.5), c(-0.5, 0.5))
poly.df = do.call(rbind, lapply(seq_along(bc), function(k){ ll = idx2lonlat(bc[k] + corners[,1], br[k] + corners[,2]); data.frame(id = k, lon = ll[,1], lat = ll[,2]) }))
fl.ll = idx2lonlat(bc, br)
contour.df = function(z, levels){ M = matrix(NA, max(bc) + 1, max(br) + 1); M[cbind(bc + 1, br + 1)] = z
    iso = isolines(x = 0:max(bc), y = 0:max(br), z = t(M), levels = levels)
    do.call(rbind, lapply(seq_along(iso), function(l){ if(length(iso[[l]]$x) == 0) return(NULL)
        ll = idx2lonlat(iso[[l]]$x, iso[[l]]$y); data.frame(lon = ll[,1], lat = ll[,2], group = paste(l, iso[[l]]$id)) })) }
map.fl = NULL; map.rs = NULL
plot.fl = function(j, emp, z.solid, z.dashed, title = NULL, bg = TRUE, z.dotted = NULL){
    emp[j] = NA; fill.df = poly.df; fill.df$emp = emp[fill.df$id]
    ewbreaks = c(-82.9, -82.5, -82.1, -81.6); nsbreaks = c(27.7, 28, 28.4, 28.8)
    (if(bg && has.ggmap) ggmap(map.fl) else ggplot() + theme_bw()) +
    geom_polygon(data = fill.df, aes(x = lon, y = lat, group = id, fill = emp), alpha = 0.8, colour = NA) +
    colorspace::scale_fill_continuous_divergingx("RdYlBu", limits = c(1.2, 2), mid = exp(1.6), alpha = 0.8, name = expression(hat(theta)[2]), trans = "exp", na.value = "grey40") +
    geom_path(data = contour.df(z.solid, brks), aes(x = lon, y = lat, group = group), colour = "black", linetype = "solid") +
    geom_path(data = contour.df(z.dashed, brks), aes(x = lon, y = lat, group = group), colour = "black", linetype = "dashed") +
    {if(!is.null(z.dotted)) geom_path(data = contour.df(z.dotted, brks), aes(x = lon, y = lat, group = group), colour = "black", linetype = "dotted")} +
    geom_point(data = data.frame(lon = fl.ll[j,1], lat = fl.ll[j,2]), aes(x = lon, y = lat), shape = 4, size = 3, stroke = 1.2) +
    coord_fixed(ratio = 1/(0.01796407/0.01912047), xlim = c(-82.9, -81.6), ylim = c(27.5, 28.9), expand = FALSE) + labs(x = "Longitude", y = "Latitude", title = title) +
    scale_x_continuous(breaks = ewbreaks, labels = paste(" ", -ewbreaks, "ºW")) + scale_y_continuous(breaks = nsbreaks, labels = paste(" ", nsbreaks, "ºN")) +
    theme(axis.text = element_text(size = 10), axis.title = element_text(size = 14), axis.text.y = element_text(angle = 90, vjust = 0.5, hjust = 1),
          legend.title = element_text(size = 14), legend.position = "right", plot.title = element_text(size = 10), plot.margin = unit(c(0.2, 0.2, 0, 0.5), "cm")) }

### Red Sea ###
rs = readRDS("data/redsea_sub_gev.rds")
plot.rs = function(j, emp, z.solid, z.dashed, title = NULL, bg = TRUE, z.dotted = NULL){
    xlim = range(rs$lonlat[,1]) + c(-0.4, 0.4); ylim = range(rs$lonlat[,2]) + c(-0.3, 0.3)
    dd = data.frame(lon = round(rs$lonlat[,1], 5), lat = round(rs$lonlat[,2], 5), emp = emp, s = z.solid, a = z.dashed, o = if(is.null(z.dotted)) NA else z.dotted); dd[j, -(1:2)] = NA
    (if(bg && has.ggmap) ggmap(map.rs) else ggplot() + theme_bw()) +
    geom_tile(data = dd, aes(x = lon, y = lat, fill = emp), alpha = 0.8) +
    colorspace::scale_fill_continuous_divergingx("RdYlBu", limits = c(1, 2), mid = exp(1.6), alpha = 0.8, name = expression(hat(theta)[2]), trans = "exp") +
    stat_contour(data = dd, aes(x = lon, y = lat, z = s), breaks = brks, colour = "black", linetype = "solid") +
    stat_contour(data = dd, aes(x = lon, y = lat, z = a), breaks = brks, colour = "black", linetype = "dashed") +
    {if(!is.null(z.dotted)) stat_contour(data = dd, aes(x = lon, y = lat, z = o), breaks = brks, colour = "black", linetype = "dotted")} +
    geom_point(data = data.frame(lon = rs$lonlat[j,1], lat = rs$lonlat[j,2]), aes(x = lon, y = lat), shape = 4, size = 3, stroke = 1.2) +
    coord_fixed(xlim = xlim, ylim = ylim, expand = FALSE) + labs(x = "Longitude", y = "Latitude", title = title) +
    scale_x_continuous(breaks = seq(34, 40, 1), labels = function(x) paste0(x, "ºE")) + scale_y_continuous(breaks = seq(22, 28, 1), labels = function(x) paste0(x, "ºN")) +
    theme(axis.text = element_text(size = 10), axis.title = element_text(size = 14), axis.text.y = element_text(angle = 90, vjust = 0.5, hjust = 0.5),
          legend.title = element_text(size = 14), legend.position = "right", plot.title = element_text(size = 10), plot.margin = unit(c(0.2, 0.2, 0, 0.3), "cm")) }

one.map = function(fit, M, j, bg){ sc = M$score[M$score$site == j, ]; rk = match(j, M$score$site[order(-M$score$gain)])
    ll = if(grepl("^florida", fit)) fl.ll[j, ] else rs$lonlat[j, ]
    title = if(bg) NULL else sprintf("%s: site %d (%.2fE, %.2fN), rank %d of %d; gain %.4f, sBR closer at %.0f%% of sites, |sBR - BR| %.4f", fit, j, ll[1], ll[2],
                                     rk, nrow(M$score), sc$gain, 100*sc$win, sc$sep)
    (if(grepl("^florida", fit)) plot.fl else plot.rs)(j, M$emp[, j], M$BR[, j], M$sBR[, j], title, bg) }
if(identical(mode, "all")){ nc = as.integer(a[2]); if(is.na(nc)) nc = 6
    invisible(parallel::mclapply(fits, function(fit){ M = readRDS(file.path(in.dir, paste0(fit, ".rds")))
        pdf(file.path(in.dir, sprintf("allrefs_%s.pdf", fit)), width = if(grepl("^florida", fit)) 6.4 else 5.6, height = 6)
        for(j in M$score$site[order(-M$score$gain)]) suppressWarnings(suppressMessages(print(one.map(fit, M, j, FALSE))))
        dev.off(); cat("written", fit, "\n") }, mc.cores = nc, mc.preschedule = FALSE))
} else if(identical(mode, "png")){ fit = a[2]; sites = as.integer(strsplit(a[3], ",")[[1]]); out = if(length(a) >= 4) a[4] else file.path(in.dir, "png")
    dir.create(out, showWarnings = FALSE, recursive = TRUE); M = readRDS(file.path(in.dir, paste0(fit, ".rds")))
    if(grepl("^florida", fit)){ e = new.env(); load(file.path(src.dir, "maps_florida.RData"), e); map.fl = e$map } else { e = new.env(); load(file.path(src.dir, "maps_RedSea.RData"), e); map.rs = e$map }
    for(j in sites){ f = file.path(out, sprintf("%s_site%d.png", fit, j))
        suppressWarnings(suppressMessages(ggsave(f, one.map(fit, M, j, TRUE), width = if(grepl("^florida", fit)) 6.4 else 5.2, height = if(grepl("^florida", fit)) 6 else 5, dpi = 150)))
        cat("written", f, "\n") }
} else if(identical(mode, "ms")){ fig.dir = file.path("figures/legacy", switch(set, shape = "shape", final = "final", "nl")); dir.create(fig.dir, showWarnings = FALSE); out = character(0)
    jf = as.integer(strsplit(a[2], ",")[[1]]); jr = as.integer(strsplit(a[3], ",")[[1]])
    sv = function(f, p, w, h) suppressWarnings(suppressMessages(ggsave(file.path(fig.dir, f), p, width = w, height = h, dpi = 300)))
    say = function(...) out <<- c(out, sprintf(...))
    e = new.env(); load(file.path(src.dir, "maps_florida.RData"), e); map.fl = e$map
    say("Florida reference blocks %s at %s", paste(jf, collapse = ", "), paste(sprintf("(%.2fW, %.2fN)", -fl.ll[jf,1], fl.ll[jf,2]), collapse = ", "))
    for(p in c("1", "10", "Inf")){ fm = file.path(in.dir, sprintf("florida_p%s%s.rds", p, fl.sfx)); if(!file.exists(fm)){ say("p = %s: no fit", p); next }
        M = readRDS(fm); sc = M$score; o = order(-if(shape) sc$gain.all else sc$gain)                        # shape: the supplement's rule (all other blocks)
        for(r in 1:2){ j = jf[r]
            sv(sprintf("florida_extcoef_p_%s_sel%d.png", p, r), plot.fl(j, M$emp[, j], M$BR[, j], M$sBR[, j]), 6.4, 6)
            if(!shape) sv(sprintf("florida_extcoef3_p_%s_sel%d.png", p, r), plot.fl(j, M$emp[, j], M$BR[, j], M$sBR[, j], z.dotted = M$limit[, j]), 6.4, 6) }   # shape: no xibar -> Inf limit (xibar = 1 fixed)
        say("p = %s: sBR closer to emp than BR on average over all other blocks for %d of %d reference blocks (%d inside the contours); selected blocks rank %s by gain, gain %s, win %s, sep %s",
            p, sum(sc$gain.all > 0), nrow(sc), sum(sc$gain > 0), paste(match(jf, sc$site[o]), collapse = ", "), paste(sprintf("%.4f", sc$gain[jf]), collapse = ", "),
            paste(sprintf("%.2f", sc$win[jf]), collapse = ", "), paste(sprintf("%.4f", sc$sep[jf]), collapse = ", ")) }
    e = new.env(); load(file.path(src.dir, "maps_RedSea.RData"), e); map.rs = e$map
    R = lapply(c(spectral = "redsea_sub_gev_", block = "redsea_sub_gev_block60_u10o_", pairwise = "redsea_sub_gev_pairwise50_"), function(f) paste0(f, rs.k)); R = lapply(R, function(f) readRDS(file.path(in.dir, paste0(f, ".rds"))))
    say("Red Sea reference cells %s at %s", paste(jr, collapse = ", "), paste(sprintf("(%.2fE, %.2fN)", rs$lonlat[jr,1], rs$lonlat[jr,2]), collapse = ", "))
    for(r in 1:2){ j = jr[r]; emp = R$pairwise$emp[, j]
        sv(sprintf("redsea_sub_extcoef_sel%d.png", r), plot.rs(j, emp, R$spectral$BR[, j], R$block$BR[, j], z.dotted = R$pairwise$BR[, j]), 5.2, 5)
        sv(sprintf("redsea_sub_extcoef_block_sel%d.png", r), plot.rs(j, emp, R$block$BR[, j], R$block$sBR[, j]), 5.2, 5)
        sv(sprintf("redsea_sub_extcoef_pairwise_sel%d.png", r), plot.rs(j, emp, R$pairwise$BR[, j], R$pairwise$sBR[, j]), 5.2, 5) }
    for(j in c(jr, rs$ref.sites)){ nb = setdiff(seq_len(nrow(rs$lonlat)), j); md = function(x, y) mean(abs(x[nb, j] - y[nb, j]))
        say("cell %d: mean |BR block - BR pairwise| %.3f, |BR spectral - BR pairwise| %.3f, |BR spectral - BR block| %.3f; |sBR - BR| block %.4f, pairwise %.3f",
            j, md(R$block$BR, R$pairwise$BR), md(R$spectral$BR, R$pairwise$BR), md(R$spectral$BR, R$block$BR), md(R$block$sBR, R$block$BR), md(R$pairwise$sBR, R$pairwise$BR)) }
    for(f in names(R)){ sc = R[[f]]$score; o = order(-sc$gain)
        say("%s: sBR closer to emp than BR on average over all other cells for %d of %d reference cells (%d inside the contours); selected cells rank %s by gain, gain %s, win %s, sep %s",
            f, sum(sc$gain.all > 0), nrow(sc), sum(sc$gain > 0), paste(match(jr, sc$site[o]), collapse = ", "), paste(sprintf("%.4f", sc$gain[jr]), collapse = ", "),
            paste(sprintf("%.2f", sc$win[jr]), collapse = ", "), paste(sprintf("%.4f", sc$sep[jr]), collapse = ", ")) }
    writeLines(out, file.path(in.dir, "sel_numbers.txt")); cat(out, sep = "\n"); cat("\nwritten figures to", fig.dir, "\n")
} else stop("mode: 'all', 'png' or 'ms'")
