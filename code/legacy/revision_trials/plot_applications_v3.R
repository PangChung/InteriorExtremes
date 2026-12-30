## Maps and profile likelihoods of the applications with an estimated mean loading.
suppressMessages({ library(sf); library(ggplot2); library(isoband); library(Matrix) })
has.ggmap = requireNamespace("ggmap", quietly = TRUE); if(has.ggmap) suppressMessages(library(ggmap))
fig.dir = "figures/legacy/af"; dir.create(fig.dir, showWarnings = FALSE, recursive = TRUE)
in.dir = "results/legacy/app_final"; src.dir = "data"
notes = character(0); note = function(s){ cat(s, "\n"); notes <<- c(notes, s) }
fits = c(p1 = "florida_p1_k12", p10 = "florida_p10_k12", pInf = "florida_pInf_k8", redsea = "redsea_k5")
R = lapply(fits, function(f) readRDS(file.path(in.dir, paste0(f, ".rds"))))

### ======================= Florida =======================
d = readRDS("data/florida.rds"); emp.extcoef = d$emp.ref; idx.ref = d$ref.sites
e = new.env(); load(file.path(src.dir, "maps_florida.RData"), e); map = e$map                     # background map
## recover the block indices in the rotated radar grid (same construction as in application_florida_5km.R)
e = new.env(); load("data/raw/application_florida.RData", e)
ids = as.numeric(sub("P", "", names(e$tmp)[-1])); rm(e); invisible(gc())
grid.sf = read_sf(file.path(src.dir, "Florida/DOPGrid/DOPGrid.shp"))
xy = suppressWarnings(st_coordinates(st_centroid(grid.sf)))[match(ids, grid.sf$PIXEL), 1:2]
phi = atan2(14, 1858); Rm = matrix(c(cos(phi), sin(phi), -sin(phi), cos(phi)), 2)
xr = xy %*% t(Rm); xr.min = apply(xr, 2, min)
col = round((xr[,1] - xr.min[1])/1888); row = round((xr[,2] - xr.min[2])/1991)
b = 3
key = paste(col %/% b, row %/% b); tb = table(key); keep.key = names(tb)[tb >= b*b/2]
stopifnot(length(keep.key) == nrow(d$loc.km))
bc = as.integer(sapply(strsplit(keep.key, " "), `[`, 1)); br = as.integer(sapply(strsplit(keep.key, " "), `[`, 2))
idx2lonlat = function(i, j){ rot = cbind(xr.min[1] + 1888*(b*i + (b - 1)/2), xr.min[2] + 1991*(b*j + (b - 1)/2)); utm = rot %*% Rm
    st_coordinates(st_transform(st_as_sf(data.frame(x = utm[,1], y = utm[,2]), coords = c("x", "y"), crs = st_crs(grid.sf)), 4326)) }
corners = rbind(c(-0.5, -0.5), c(0.5, -0.5), c(0.5, 0.5), c(-0.5, 0.5))
poly.df = do.call(rbind, lapply(seq_along(bc), function(k){ ll = idx2lonlat(bc[k] + corners[,1], br[k] + corners[,2]); data.frame(id = k, lon = ll[,1], lat = ll[,2]) }))
contour.df = function(z, levels){ M = matrix(NA, max(bc) + 1, max(br) + 1); M[cbind(bc + 1, br + 1)] = z
    iso = isolines(x = 0:max(bc), y = 0:max(br), z = t(M), levels = levels)
    do.call(rbind, lapply(seq_along(iso), function(l){ if(length(iso[[l]]$x) == 0) return(NULL)
        ll = idx2lonlat(iso[[l]]$x, iso[[l]]$y); data.frame(lon = ll[,1], lat = ll[,2], group = paste(l, iso[[l]]$id)) })) }
brks = c(1.2, 1.5, 1.7, 1.75, 1.8, 1.85, 1.9, 1.95)
ref.ll = idx2lonlat(bc[idx.ref], br[idx.ref])
coord.ratio = 0.01796407/0.01912047
ewbreaks = c(-82.9, -82.5, -82.1, -81.6); nsbreaks = c(27.7, 28, 28.4, 28.8)
ewlabels = unlist(lapply(-ewbreaks, function(x) paste(" ", abs(x), "ºW"))); nslabels = unlist(lapply(nsbreaks, function(x) paste(" ", x, "ºN")))
plot.map = function(r, z.solid, z.dashed, z.dotted = NULL){
    emp = emp.extcoef[,r]; emp[idx.ref[r]] = NA; fill.df = poly.df; fill.df$emp = emp[fill.df$id]
    (if(has.ggmap) ggmap(map) else ggplot() + theme_bw()) +
    geom_polygon(data = fill.df, aes(x = lon, y = lat, group = id, fill = emp), alpha = 0.8, colour = NA) +
    colorspace::scale_fill_continuous_divergingx("RdYlBu", limits = c(1.2, 2), mid = exp(1.6), alpha = 0.8, name = expression(hat(theta)[2]), trans = "exp", na.value = "grey40") +
    geom_path(data = contour.df(z.solid, brks), aes(x = lon, y = lat, group = group), colour = "black", linetype = "solid") +
    geom_path(data = contour.df(z.dashed, brks), aes(x = lon, y = lat, group = group), colour = "black", linetype = "dashed") +
    {if(!is.null(z.dotted)) geom_path(data = contour.df(z.dotted, brks), aes(x = lon, y = lat, group = group), colour = "black", linetype = "dotted")} +
    geom_point(data = data.frame(lon = ref.ll[r,1], lat = ref.ll[r,2]), aes(x = lon, y = lat), shape = 4, size = 3, stroke = 1.2) +
    coord_fixed(ratio = 1/coord.ratio, xlim = c(-82.9, -81.6), ylim = c(27.5, 28.9), expand = FALSE) + labs(x = "Longitude", y = "Latitude") +
    scale_x_continuous(breaks = ewbreaks, labels = ewlabels) + scale_y_continuous(breaks = nsbreaks, labels = nslabels) +
    theme(axis.text = element_text(size = 10), axis.title.x = element_text(size = 14), axis.title.y = element_text(size = 14),
          axis.text.y = element_text(angle = 90, vjust = 0.5, hjust = 1), legend.title = element_text(size = 14), legend.position = "right",
          plot.margin = unit(c(0.2, 0.2, 0, 0.5), "cm")) }
for(p in c("1", "10", "Inf")){ r0 = R[[paste0("p", p)]]; stopifnot(all(r0$theta$ref.sites == idx.ref))
    for(r in 1:2){ M = r0$theta$maps[[r]]; stopifnot(max(abs(M[,"emp"] - emp.extcoef[,r]), na.rm = TRUE) < 1e-12)
        suppressMessages(ggsave(file.path(fig.dir, sprintf("florida_extcoef_p_%s_ref%d.png", p, r)), plot.map(r, M[,"BR"], M[,"sBR"]), width = 6.4, height = 6, dpi = 300))
        suppressMessages(ggsave(file.path(fig.dir, sprintf("florida_extcoef3_p_%s_ref%d.png", p, r)), plot.map(r, M[,"BR"], M[,"sBR"], M[,"limit"]), width = 6.4, height = 6, dpi = 300)) } }

### ======================= Red Sea =======================
rs = readRDS("data/redsea.rds"); r0 = R$redsea; stopifnot(all(r0$theta$ref.sites == rs$ref.sites))
e = new.env(); load(file.path(src.dir, "maps_RedSea.RData"), e); map.rs = e$map; xlim = e$xlim; ylim = e$ylim
stopifnot(max(abs(e$loc.sub - rs$lonlat)) < 1e-10)
e2 = new.env(); load("data/legacy/fitted_extcoef_RedSea.RData", e2); FL = e2$fitted.extcoef.mat.list
brks.emp = c(1.2, 1.5, 1.7, 1.75, 1.8, 1.85, 1.9, 1.95)
ewbreaks = seq(34.4, 41.6, 2.4); nsbreaks = seq(15.6, 26.4, 3.6)
ewlabels = unlist(lapply(ewbreaks, function(x) paste(" ", abs(x), "ºE"))); nslabels = unlist(lapply(nsbreaks, function(x) paste(" ", x, "ºN")))
plot.rs = function(r, z.solid, z.dashed, z.dotted = NULL){ j = rs$ref.sites[r]
    dd = data.frame(lon = round(rs$lonlat[,1], 5), lat = round(rs$lonlat[,2], 5), emp = rs$emp.ref[,r], s = z.solid, a = z.dashed, o = if(is.null(z.dotted)) NA else z.dotted)
    dd[j, -(1:2)] = NA
    (if(has.ggmap) ggmap(map.rs) else ggplot() + theme_bw()) +
    geom_tile(data = dd, aes(x = lon, y = lat, fill = emp), alpha = 0.8) +
    colorspace::scale_fill_continuous_divergingx("RdYlBu", limits = c(1, 2), mid = exp(1.6), alpha = 0.8, name = expression(hat(theta)[2]), trans = "exp") +
    coord_fixed() + stat_contour(data = dd, aes(x = lon, y = lat, z = a), breaks = brks.emp, colour = "black", linetype = "dashed") +
    stat_contour(data = dd, aes(x = lon, y = lat, z = s), breaks = brks.emp, colour = "black", linetype = "solid") +
    {if(!is.null(z.dotted)) stat_contour(data = dd, aes(x = lon, y = lat, z = o), breaks = brks.emp, colour = "black", linetype = "dotted")} +
    labs(x = "Longitude", y = "Latitude") +
    scale_x_continuous(breaks = ewbreaks, labels = ewlabels, expand = c(0, 0), limits = xlim) +
    scale_y_continuous(breaks = nsbreaks, labels = nslabels, expand = c(0, 0), limits = ylim) +
    geom_point(data = data.frame(lon = rs$lonlat[j,1], lat = rs$lonlat[j,2]), aes(x = lon, y = lat), shape = 4, size = 3, stroke = 1.2) +
    theme(axis.text = element_text(size = 10), strip.text = element_text(size = 14), axis.title.x = element_text(size = 14),
          axis.title.y = element_text(size = 14), axis.text.y = element_text(angle = 90, vjust = 0.5, hjust = 1),
          legend.title = element_text(size = 14), legend.position = "right", plot.margin = unit(c(0.2, 0.2, 0, 0.5), "cm")) }
sv = function(f, p) suppressWarnings(suppressMessages(ggsave(file.path(fig.dir, f), p, width = 5, height = 6, dpi = 300)))
for(r in 1:2){ M = r0$theta$maps[[r]]; j = rs$ref.sites[r]
    sv(sprintf("redsea_extcoef_ref%d.png", r), plot.rs(r, M[,"BR"], M[,"sBR"]))
    sv(sprintf("redsea_extcoef3_ref%d.png", r), plot.rs(r, M[,"BR"], M[,"sBR"], M[,"limit"]))
    thc = as.numeric(FL[[3]][, j]); thv = as.numeric(FL[[4]][, j]); thc[j] = NA; thv[j] = NA
    sv(sprintf("redsea_extcoef_BR_ref%d.png", r), plot.rs(r, M[,"BR"], thv, thc))      # solid spectral BR, dashed BR^v, dotted BR^c
    nb = setdiff(seq_len(nrow(M)), j)
    note(sprintf("Red Sea ref %d (site %d): mean |theta diff| spectral BR vs BR^c %.4f, vs BR^v %.4f, BR^c vs BR^v %.4f; sBR vs BR %.4f\n", r, j,
                mean(abs(M[nb,"BR"] - thc[nb])), mean(abs(M[nb,"BR"] - thv[nb])), mean(abs(thc[nb] - thv[nb])), mean(abs(M[nb,"sBR"] - M[nb,"BR"])))) }
## BR^v estimate re-expressed: (lambda, zeta, m) and (lambda/m, zeta -+ pi/2, 1/m) give the same semivariogram
e3 = new.env(); load("data/legacy/application_results.RData", e3); A0 = e3$data.RedSea; A0 = A0[A0$type == "full" & A0$case == "BR", ]
for(i in seq_len(nrow(A0))) note(sprintf("Red Sea BR (%s), previous version: lambda %.4f, vartheta %.4f, zeta %.6f, m %.4f; equivalent (lambda/m, zeta - sign(zeta) pi/2, 1/m) = (%.2f, %.2f, %.2f, %.2f)",
    A0$method[i], A0$lambda[i], A0$vartheta[i], A0$theta[i], A0$a[i], A0$lambda[i]/A0$a[i], A0$vartheta[i], A0$theta[i] - sign(A0$theta[i])*pi/2, 1/A0$a[i]))
writeLines(notes, "results/legacy/manuscript/app_plot_numbers.txt")

### ======================= profile =======================
prof = function(r){ pf = Sys.glob(file.path(in.dir, sprintf("%s_profile_*.rds", r$name)))
    pts = unlist(lapply(pf, function(f) unlist(readRDS(f), recursive = FALSE)), recursive = FALSE)
    P = rbind(data.frame(xibar = sapply(pts, `[[`, "xibar"), ll = -r$n*sapply(pts, `[[`, "value"), sbr = FALSE),
              data.frame(xibar = r$sbr$par[["xibar"]], ll = -r$n*r$sbr$value, sbr = TRUE))
    P[order(P$xibar), ] }
lab = c(p1 = "Florida~r[1]~(k==12)", p10 = "Florida~r[10]~(k==12)", pInf = "Florida~r[infinity]~(k==8)", redsea = "Red~Sea~(k==5)")
PP = NULL; HL = NULL
for(nm in names(fits)){ r = R[[nm]]; P = prof(r); mx = max(P$ll)
    if(nm == "p1") P = P[P$xibar < 1, ]                                                     # upward searches did not converge
    P$rel = P$ll - mx; P$panel = lab[[nm]]; PP = rbind(PP, P)
    HL = rbind(HL, data.frame(panel = lab[[nm]], y = c(-r$n*r$br$value, -r$n*r$limit$value) - mx, model = c("BR", "limit"))) }
PP$panel = factor(PP$panel, lab); HL$panel = factor(HL$panel, lab)
tk = c(-1000, -100, -10, -1, 0, 1, 10)
p = ggplot(PP[!PP$sbr, ], aes(x = asinh(xibar), y = rel)) + geom_line() + geom_point(size = 1.5) +
    geom_point(data = PP[PP$sbr, ], shape = 17, size = 3, colour = "red") +
    geom_hline(data = HL, aes(yintercept = y, linetype = model)) + scale_linetype_manual(values = c(BR = "dashed", limit = "dotted"), name = NULL,
        labels = c(BR = "BR", limit = expression(sBR~(bar(xi)%->%infinity)))) +
    scale_x_continuous(breaks = asinh(tk), labels = tk) + facet_wrap(~ panel, scales = "free", labeller = label_parsed) +
    labs(x = expression(bar(xi)), y = "profile log-likelihood (relative to the maximum)") +
    theme(axis.text = element_text(size = 12), strip.text = element_text(size = 14), axis.title = element_text(size = 14),
          legend.text = element_text(size = 12), legend.position = "bottom")
ggsave(file.path(fig.dir, "profile_xibar.pdf"), p, width = 10, height = 7)
cat("written figures to", fig.dir, "\n")
