## Store the daily Red Sea surface temperatures and the fitted trends compactly in data/raw/redsea_sst.rds, from data/raw/Trends_fits.RData
## (neither file is in the repository). Temperatures are integers in units of 0.01 degrees Celsius, the resolution of the source data.
##   Rscript code/application/prep_redsea_sst.R
e = new.env(); load("data/raw/Trends_fits.RData", e)
sst = round(100*(e$est.mean + e$residuals1)); storage.mode(sst) = "integer"
b = e$est.par.mean; b[is.na(b)] = 0                                          # the last seasonal term is redundant with the intercept
saveRDS(list(sst = sst, lonlat = e$loc.sub, year = rep(1985:2015, each = 365), day = rep(1:365, 31), X = e$X, mean.coef = b, log.sd.coef = e$est.par.sd,
             note = "sst: daily sea surface temperature, 0.01 degrees Celsius, days x cells (365 days per year); X %*% mean.coef: seasonal cycle and linear trend; exp(cbind(1, X[,2]) %*% log.sd.coef): standard deviation"),
        "data/raw/redsea_sst.rds", compress = "xz")
source("code/R/redsea_anomalies.R"); cat("largest difference from the original anomalies:", max(abs(redsea.anomalies() - e$residuals2)), "\n")
