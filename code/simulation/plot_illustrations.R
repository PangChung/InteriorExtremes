## Bivariate extremal coefficient of the sBR model (closed form):
##   figures/paper/af/bivariate_extcoef_af.pdf   Figure 1(a): theta_2 against (xi_1 + xi_2)/2 and gamma_12, for xi_1 - xi_2 = 0.5, 1, 2
##   figures/paper/nl/extcoef_spatial_nl.pdf     Figure 2: maps of theta_2 with respect to two sites of a 32 x 32 grid, gamma(h) = |h|/16,
##                                               xi(s) = 1 + sum_j b_j K_j(s), K the non-linear thin-plate functions of rank 7
## and the ranges of the plotted values in results/tables_simulation/illustrations.txt.
##   Rscript code/simulation/plot_illustrations.R
suppressMessages({ library(ggplot2); library(directlabels); library(gridExtra); library(ggpubr) })
source("code/R/model.R")
for(f in c("af", "nl")) dir.create(file.path("figures/paper", f), showWarnings = FALSE, recursive = TRUE)
## thin-plate regression spline basis without the constant: x and y first, orthogonal, unit sd (as in code/application/prep_data.R)
tprs.basis = function(loc, k){ df = data.frame(x = loc[,1], y = loc[,2]); xy = cbind(df$x - mean(df$x), df$y - mean(df$y))
    X = if(k == 3) xy else mgcv::smoothCon(mgcv::s(x, y, bs = "tp", k = k), data = df, knots = NULL, absorb.cons = TRUE)[[1]]$X
    q = qr(cbind(xy, X), tol = 1e-7); B = qr.Q(q)[, seq_len(q$rank), drop = FALSE]*sqrt(nrow(loc)); stopifnot(q$rank == k - 1)
    sg = sign(colSums(B*cbind(xy, X)[, q$pivot[seq_len(q$rank)]])); sg[sg == 0] = 1; B %*% diag(sg, ncol(B)) }
log.lines = character(0); say = function(...){ s = sprintf(...); cat(s, "\n"); log.lines <<- c(log.lines, s) }

## ---- Figure 1(a) ----
mgrid = seq(-6, 6, length = 81); ggrid = seq(0.05, 4, length = 81); Dvals = c(0.5, 1, 2)
p.list = list()
for(i in seq_along(Dvals)){ Dl = Dvals[i]; G = expand.grid(x = mgrid, y = ggrid)
    G$z = mapply(function(m, g) theta.pair(g, m + Dl/2, m - Dl/2), G$x, G$y)
    ## behaviour in the mean loading, against the two Brown-Resnick limits
    Z = matrix(G$z, length(mgrid)); dz = apply(Z, 2, diff)
    lim.hi = 2*pnorm(sqrt(ggrid/2 + Dl^2/4)); lim.lo = 2*pnorm(sqrt(ggrid/2))
    reach = sapply(seq_along(ggrid), function(j) mgrid[which(abs(Z[, j] - lim.hi[j]) < 1e-3)[1]])
    say("Fig 1(a), Delta = %g: min increment in the mean loading %.2e (negative => not monotone); theta range %.4f-%.4f; within 1e-3 of upper limit from mean loading %.2f-%.2f; gap to lower limit at m = -6: max %.4f",
        Dl, min(dz), min(G$z), max(G$z), min(reach, na.rm = TRUE), max(reach, na.rm = TRUE), max(Z[1, ] - lim.lo))
    brks = round(quantile(G$z, probs = seq(0.01, 0.99, length.out = 4)), 2)
    p.list[[i]] = ggplot(G, aes(x = x, y = y, z = z)) + geom_tile(aes(fill = z)) +
        scale_fill_distiller(palette = "RdBu", limits = c(1, 2)) + geom_contour(colour = "black", breaks = brks) +
        geom_dl(aes(label = sprintf("%.2f", after_stat(level))), breaks = brks, stat = "contour",
                method = list(dl.trans(x = max(0.01, x), y = max(0.01, y)), "smart.grid")) +
        labs(title = bquote(xi[1] - xi[2] == .(Dl)), x = expression((xi[1] + xi[2])/2), y = expression(gamma[12]), fill = expression(theta[2])) +
        theme(axis.text = element_text(size = 10), strip.text = element_text(size = 14), axis.title.x = element_text(size = 14),
              axis.title.y = element_text(size = 14), plot.title = element_text(hjust = 0.5, size = 14), legend.title = element_text(size = 14),
              legend.position = "none") }
p.list[[length(Dvals) + 1]] = as_ggplot(get_legend(p.list[[1]] + theme(legend.position = "right")))
pdf("figures/paper/af/bivariate_extcoef_af.pdf", width = 10, height = 3, onefile = TRUE)
grid.arrange(grobs = p.list, nrow = 1, widths = c(5, 5, 5, 1)); invisible(dev.off())

## ---- Figure 2 ----
d = 32; coord = as.matrix(expand.grid(1:d, 1:d)); D0 = as.matrix(dist(coord)); Gam = vario.iso(D0, 16, 1)
K = tprs.basis(coord, 7)[, -(1:2)]; xibar = 1
cases = list(c(1.5, 0, 0, 0), c(0, 0, 0, 1.5), c(-0.5, -1, 0.5, 0.5))
lab.of = function(b) sprintf("bold(b)==(list(%s))", paste(b, collapse = ","))
refs = rbind(c(11, 11), c(25, 16)); data = NULL
for(r in 1:2){ k0 = which(coord[,1] == refs[r,1] & coord[,2] == refs[r,2]); oth = setdiff(seq_len(nrow(coord)), k0)
    for(cs in c(list(NULL), cases)){ xi = xibar + if(is.null(cs)) rep(0, nrow(coord)) else c(K %*% cs)
        z = sapply(oth, function(j) theta.pair(Gam[k0, j], xi[k0], xi[j]))
        if(r == 1) say("Fig 2, %s: loading range %.2f to %.2f", if(is.null(cs)) "BR" else lab.of(cs), min(xi), max(xi))
        data = rbind(data, data.frame(x = c(coord[oth, 1], coord[k0, 1]), y = c(coord[oth, 2], coord[k0, 2]), z = c(z, 1),
                                      idx.case = if(is.null(cs)) "Brown-Resnick~(bold(b)==0)" else lab.of(cs), idx.center = r)) } }
say("Fig 2: theta range over all panels (excluding the reference) %.3f-%.3f; per panel max: %s", min(data$z[data$z > 1]), max(data$z),
    paste(tapply(data$z, paste(data$idx.center, data$idx.case), function(z) sprintf("%.3f", max(z))), collapse = ", "))
brks = c(1.3, 1.5, 1.7, 1.9)
labels = c("Brown-Resnick~(bold(b)==0)", sapply(cases, lab.of))
mkp = function(r){ dd = subset(data, idx.center == r); dd$idx.case = factor(dd$idx.case, levels = labels, labels = labels)
    ggplot(dd, aes(x = x, y = y, z = z)) + geom_tile(aes(fill = z)) + facet_wrap(~ idx.case, labeller = label_parsed) +
        scale_fill_distiller(palette = "RdBu") + geom_contour(colour = "black", breaks = brks) +
        geom_dl(aes(label = sprintf("%.2f", after_stat(level))), method = "bottom.pieces", breaks = brks, stat = "contour") +
        theme(axis.text = element_text(size = 12), strip.text = element_text(size = 16), axis.title.x = element_text(size = 16),
              axis.title.y = element_text(size = 16), plot.title = element_text(hjust = 0.5, size = 16), legend.title = element_text(size = 16)) +
        coord_fixed() + labs(x = expression(s[1]), y = expression(s[2]), fill = expression(theta[2])) +
        annotate("text", x = refs[r,1], y = refs[r,2], label = "*", size = 10, color = "red", vjust = 0.8, hjust = 0.5) }
pdf("figures/paper/nl/extcoef_spatial_nl.pdf", width = 15, height = 7, onefile = TRUE)
grid.arrange(grobs = list(mkp(1), mkp(2)), ncol = 2); invisible(dev.off())
out.dir = "results/tables_simulation"; dir.create(out.dir, showWarnings = FALSE, recursive = TRUE); writeLines(log.lines, file.path(out.dir, "illustrations.txt"))
