## Empirical bivariate extremal coefficients for all pairs of sites, and the geometry of the Florida blocks. Writes to
## results/extcoef_empirical/:
##   florida.rds       joint exceedances of 100 on the unit Pareto scale, all hours (needs data/raw/florida_hourly.RData, not in the repository)
##   redsea.rds        madogram-type estimator from the 31 annual maxima on the unit Frechet scale
##   florida_geom.rds  position of the blocks in the rotated radar grid (needs data/raw/application_florida.RData, not in the repository)
##   Rscript code/application/extcoef_empirical.R
out.dir = "results/extcoef_empirical"; dir.create(out.dir, showWarnings = FALSE, recursive = TRUE)

### Florida (margins as in prep_data.R) ###
if(file.exists("data/raw/florida_hourly.RData")){
d = readRDS("data/florida.rds"); e = new.env(); load("data/raw/florida_hourly.RData", e); Y = e$Y; rm(e)
pwm.gpd = function(y){ y = sort(y); n = length(y); p = (seq_len(n) - 0.35)/n; a0 = mean(y); a1 = mean((1 - p)*y); c(2 - a0/(a0 - 2*a1), 2*a0*a1/(a0 - 2*a1)) }
to.pareto = function(y){ n = length(y); Fe = rank(y, ties.method = "average")/(n + 1); thr = quantile(y[y > 0], 0.95, names = FALSE); ex = y > thr
    if(sum(ex) >= 30){ pr = pwm.gpd(y[ex] - thr); z = pmax(1 + pr[1]*(y[ex] - thr)/pr[2], 1e-300); Fe[ex] = 1 - pmax(mean(ex)*z^(-1/pr[1]), 0.1/(n + 1)) }
    1/(1 - Fe) }
Z = apply(Y, 2, to.pareto); Z[Y == 0] = 0; rm(Y); C = crossprod(1*(Z > 100)); ne = diag(C)
emp = 2 - 2*C/outer(ne, ne, "+"); diag(emp) = 1; dimnames(emp) = NULL
stopifnot(max(abs(emp[, d$ref.sites] - d$emp.ref)) < 1e-12); saveRDS(emp, file.path(out.dir, "florida.rds")) }

### Red Sea ###
d = readRDS("data/redsea_sub_gev.rds"); Z = d$Z
emp = sapply(seq_len(ncol(Z)), function(j) pmin(2, pmax(1, 1/colMeans(1/pmax(Z, Z[, j]))))); diag(emp) = 1
stopifnot(max(abs(emp[, d$ref.sites] - d$emp.ref)) < 1e-12); saveRDS(emp, file.path(out.dir, "redsea.rds"))

### geometry of the Florida blocks: 3 x 3 pixels of the radar grid, rotated by phi ###
if(file.exists("data/raw/application_florida.RData")){ suppressMessages(library(sf))
    e = new.env(); load("data/raw/application_florida.RData", e); ids = as.numeric(sub("P", "", names(e$tmp)[-1])); rm(e)
    grid.sf = read_sf("data/Florida/DOPGrid/DOPGrid.shp"); xy = suppressWarnings(st_coordinates(st_centroid(grid.sf)))[match(ids, grid.sf$PIXEL), 1:2]
    phi = atan2(14, 1858); Rm = matrix(c(cos(phi), sin(phi), -sin(phi), cos(phi)), 2); xr = xy %*% t(Rm); xr.min = apply(xr, 2, min)
    col = round((xr[,1] - xr.min[1])/1888); row = round((xr[,2] - xr.min[2])/1991); b = 3
    tb = table(paste(col %/% b, row %/% b)); key = strsplit(names(tb)[tb >= b*b/2], " "); stopifnot(length(key) == nrow(emp <- readRDS(file.path(out.dir, "florida.rds"))))
    saveRDS(list(bc = as.integer(sapply(key, `[`, 1)), br = as.integer(sapply(key, `[`, 2)), Rm = Rm, xr.min = xr.min, b = b, crs = st_crs(grid.sf)),
            file.path(out.dir, "florida_geom.rds")) }
