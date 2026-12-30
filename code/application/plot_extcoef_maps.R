## Maps of the bivariate extremal coefficients (Figures 8 and 9 and the supplementary maps): empirical values (shading) and contours of
## the fitted models with respect to a reference site (cross).
##   figures/paper/final/florida_extcoef_p_{1,10,Inf}_sel{1,2}.png          Florida: BR (solid), sBR (dashed)
##   figures/paper/florida/florida5km_extcoef_sm_p_{1,Inf}_q_0_95_ref{1,2}.png   Florida, BR model: spectral likelihood (solid), score matching (dashed)
##   figures/paper/final/redsea_sub_extcoef_{block,pairwise}_sel{1,2}.png   Red Sea: BR (solid), sBR (dashed)
##   figures/paper/final/redsea_sub_extcoef_sel{1,2}.png                    Red Sea, BR model: spectral (solid), block spectral (dashed), pairwise (dotted)
## and the numbers on the reference sites in results/tables_application/extcoef_numbers.txt. Without the package ggmap the background
## map is left out.
##   Rscript code/application/plot_extcoef_maps.R        (after extcoef_fitted.R)
suppressMessages({ library(sf); library(ggplot2); library(isoband) })
has.ggmap = requireNamespace("ggmap", quietly = TRUE); if(has.ggmap) suppressMessages(library(ggmap))
in.dir = "results/extcoef_fitted"; ref.fl = c(39, 54); ref.rs = c(31, 234)          # reference sites
for(f in c("final", "florida")) dir.create(file.path("figures/paper", f), showWarnings = FALSE, recursive = TRUE)
brks = c(1.2, 1.5, 1.7, 1.75, 1.8, 1.85, 1.9, 1.95)
save.map = function(f, p, w, h) suppressWarnings(suppressMessages(ggsave(file.path("figures/paper", f), p, width = w, height = h, dpi = 300)))
out = character(0); say = function(...) out <<- c(out, sprintf(...))
map.of = function(f){ e = new.env(); load(f, e); e$map }; map.fl = map.of("data/maps_florida.RData"); map.rs = map.of("data/maps_RedSea.RData")

### Florida ###
G = readRDS("results/extcoef_empirical/florida_geom.rds"); bc = G$bc; br = G$br
idx2lonlat = function(i, j){ rot = cbind(G$xr.min[1] + 1888*(G$b*i + (G$b - 1)/2), G$xr.min[2] + 1991*(G$b*j + (G$b - 1)/2)); utm = rot %*% G$Rm
    st_coordinates(st_transform(st_as_sf(data.frame(x = utm[,1], y = utm[,2]), coords = c("x", "y"), crs = G$crs), 4326)) }
corners = rbind(c(-0.5, -0.5), c(0.5, -0.5), c(0.5, 0.5), c(-0.5, 0.5))
poly.df = do.call(rbind, lapply(seq_along(bc), function(k){ ll = idx2lonlat(bc[k] + corners[,1], br[k] + corners[,2]); data.frame(id = k, lon = ll[,1], lat = ll[,2]) }))
fl.ll = idx2lonlat(bc, br)
contour.df = function(z, levels){ M = matrix(NA, max(bc) + 1, max(br) + 1); M[cbind(bc + 1, br + 1)] = z
    iso = isolines(x = 0:max(bc), y = 0:max(br), z = t(M), levels = levels)
    do.call(rbind, lapply(seq_along(iso), function(l){ if(length(iso[[l]]$x) == 0) return(NULL)
        ll = idx2lonlat(iso[[l]]$x, iso[[l]]$y); data.frame(lon = ll[,1], lat = ll[,2], group = paste(l, iso[[l]]$id)) })) }
plot.fl = function(j, emp, z.solid, z.dashed, z.dotted = NULL){
    emp[j] = NA; fill.df = poly.df; fill.df$emp = emp[fill.df$id]
    ewbreaks = c(-82.9, -82.5, -82.1, -81.6); nsbreaks = c(27.7, 28, 28.4, 28.8)
    (if(has.ggmap) ggmap(map.fl) else ggplot() + theme_bw()) +
    geom_polygon(data = fill.df, aes(x = lon, y = lat, group = id, fill = emp), alpha = 0.8, colour = NA) +
    colorspace::scale_fill_continuous_divergingx("RdYlBu", limits = c(1.2, 2), mid = exp(1.6), alpha = 0.8, name = expression(hat(theta)[2]), trans = "exp", na.value = "grey40") +
    geom_path(data = contour.df(z.solid, brks), aes(x = lon, y = lat, group = group), colour = "black", linetype = "solid") +
    geom_path(data = contour.df(z.dashed, brks), aes(x = lon, y = lat, group = group), colour = "black", linetype = "dashed") +
    {if(!is.null(z.dotted)) geom_path(data = contour.df(z.dotted, brks), aes(x = lon, y = lat, group = group), colour = "black", linetype = "dotted")} +
    geom_point(data = data.frame(lon = fl.ll[j,1], lat = fl.ll[j,2]), aes(x = lon, y = lat), shape = 4, size = 3, stroke = 1.2) +
    coord_fixed(ratio = 1/(0.01796407/0.01912047), xlim = c(-82.9, -81.6), ylim = c(27.5, 28.9), expand = FALSE) + labs(x = "Longitude", y = "Latitude") +
    scale_x_continuous(breaks = ewbreaks, labels = paste(" ", -ewbreaks, "ºW")) + scale_y_continuous(breaks = nsbreaks, labels = paste(" ", nsbreaks, "ºN")) +
    theme(axis.text = element_text(size = 10), axis.title = element_text(size = 14), axis.text.y = element_text(angle = 90, vjust = 0.5, hjust = 1),
          legend.title = element_text(size = 14), legend.position = "right", plot.margin = unit(c(0.2, 0.2, 0, 0.5), "cm")) }
for(p in c("1", "10", "Inf")){ M = readRDS(file.path(in.dir, sprintf("florida_p%s_k14.rds", p))); sc = M$score
    for(r in 1:2){ j = ref.fl[r]; save.map(sprintf("final/florida_extcoef_p_%s_sel%d.png", p, r), plot.fl(j, M$emp[, j], M$BR[, j], M$sBR[, j]), 6.4, 6) }
    say("Florida p = %s: sBR closer to the empirical coefficients than BR for %d of %d reference blocks", p, sum(sc$gain.all > 0), nrow(sc)) }
## BR fits by the spectral likelihood and by score matching (results/florida/score_matching.rds)
d = readRDS("data/florida.rds"); emp = readRDS("results/extcoef_empirical/florida.rds"); sm = readRDS("results/florida/score_matching.rds"); source("code/R/model.R")
theta.br = function(q, j) 2*pnorm(sqrt(vario.aniso(d$loc.km, q[1], q[2], q[3], q[4])[, j]/2))
for(p in c("1", "Inf")){ q = readRDS(sprintf("results/florida/florida_p%s_k14.rds", p))$br$par
    for(r in 1:2){ j = d$ref.sites[r]
        save.map(sprintf("florida/florida5km_extcoef_sm_p_%s_q_0_95_ref%d.png", p, r), plot.fl(j, emp[, j], theta.br(q, j), theta.br(sm[[p]]$par, j)), 6.4, 6) } }

### Red Sea ###
rs = readRDS("data/redsea_sub_gev.rds")
plot.rs = function(j, emp, z.solid, z.dashed, z.dotted = NULL){
    xlim = range(rs$lonlat[,1]) + c(-0.4, 0.4); ylim = range(rs$lonlat[,2]) + c(-0.3, 0.3)
    dd = data.frame(lon = round(rs$lonlat[,1], 5), lat = round(rs$lonlat[,2], 5), emp = emp, s = z.solid, a = z.dashed, o = if(is.null(z.dotted)) NA else z.dotted); dd[j, -(1:2)] = NA
    (if(has.ggmap) ggmap(map.rs) else ggplot() + theme_bw()) +
    geom_tile(data = dd, aes(x = lon, y = lat, fill = emp), alpha = 0.8) +
    colorspace::scale_fill_continuous_divergingx("RdYlBu", limits = c(1, 2), mid = exp(1.6), alpha = 0.8, name = expression(hat(theta)[2]), trans = "exp") +
    stat_contour(data = dd, aes(x = lon, y = lat, z = s), breaks = brks, colour = "black", linetype = "solid") +
    stat_contour(data = dd, aes(x = lon, y = lat, z = a), breaks = brks, colour = "black", linetype = "dashed") +
    {if(!is.null(z.dotted)) stat_contour(data = dd, aes(x = lon, y = lat, z = o), breaks = brks, colour = "black", linetype = "dotted")} +
    geom_point(data = data.frame(lon = rs$lonlat[j,1], lat = rs$lonlat[j,2]), aes(x = lon, y = lat), shape = 4, size = 3, stroke = 1.2) +
    coord_fixed(xlim = xlim, ylim = ylim, expand = FALSE) + labs(x = "Longitude", y = "Latitude") +
    scale_x_continuous(breaks = seq(34, 40, 1), labels = function(x) paste0(x, "ºE")) + scale_y_continuous(breaks = seq(22, 28, 1), labels = function(x) paste0(x, "ºN")) +
    theme(axis.text = element_text(size = 10), axis.title = element_text(size = 14), axis.text.y = element_text(angle = 90, vjust = 0.5, hjust = 0.5),
          legend.title = element_text(size = 14), legend.position = "right", plot.margin = unit(c(0.2, 0.2, 0, 0.3), "cm")) }
M = lapply(c(spectral = "", block = "_block60_u10o", pairwise = "_pairwise50"), function(l) readRDS(file.path(in.dir, sprintf("redsea_sub_gev%s_k20.rds", l))))
for(r in 1:2){ j = ref.rs[r]; emp = M$pairwise$emp[, j]
    save.map(sprintf("final/redsea_sub_extcoef_sel%d.png", r), plot.rs(j, emp, M$spectral$BR[, j], M$block$BR[, j], z.dotted = M$pairwise$BR[, j]), 5.2, 5)
    for(l in c("block", "pairwise")) save.map(sprintf("final/redsea_sub_extcoef_%s_sel%d.png", l, r), plot.rs(j, emp, M[[l]]$BR[, j], M[[l]]$sBR[, j]), 5.2, 5) }
for(l in names(M)) say("Red Sea, %s: sBR closer to the empirical coefficients than BR for %d of %d reference cells", l, sum(M[[l]]$score$gain.all > 0), nrow(M[[l]]$score))
u = upper.tri(M$block$BR); md = function(a, b) mean(abs(M[[a]]$BR[u] - M[[b]]$BR[u]))
say("Red Sea, BR fits, mean absolute difference over all pairs: block-pairwise %.3f, spectral-pairwise %.3f, spectral-block %.3f",
    md("block", "pairwise"), md("spectral", "pairwise"), md("spectral", "block"))
writeLines(out, "results/tables_application/extcoef_numbers.txt"); cat(out, sep = "\n")
