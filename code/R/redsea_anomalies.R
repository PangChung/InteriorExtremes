## Standardised daily anomalies of the Red Sea surface temperature (days x cells): the daily values minus a seasonal cycle and
## linear trend, divided by a standard deviation with log-linear trend, all fitted at each cell (data/raw/redsea_sst.rds).
redsea.anomalies <- function(file = "data/raw/redsea_sst.rds"){ d = readRDS(file)
    (d$sst/100 - d$X %*% d$mean.coef)/exp(cbind(1, d$X[, 2]) %*% d$log.sd.coef) }
