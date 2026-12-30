# Data

The files used for the model fits of the paper, after pre-processing.

## Florida rainfall

`florida.rds`: hourly rainfall for the Tampa Bay area, wet seasons (June-September) 1995-2019, averaged over 486 blocks of 3 x 3 radar
pixels (about 5.7 x 6.0 km) and transformed to the unit Pareto scale at each block. The file is a list with

- `X`: the 2,850 hours used in the fits (rows) at the 486 blocks (columns); 0 = dry, treated as missing;
- `hours`: their position among the 57,000 hours; `sel`: the rows used for each risk functional r_p in `p.vals`; `u`: the thresholds;
- `loc.km`: block centres in km, centred at the median;
- `basis`: the 11 loading functions; `br.start`: starting values of the Brown-Resnick fits; `ref.sites`: reference blocks of two maps.

Source: "Bayesian radar rainfall" (radar rainfall adjusted to rain gauges, pixels of 2 km, 15-minute time steps),
https://www.integratedhydrologicmodel.org/Publications; description and disclaimer in `Florida/Readme_BayesianRadarRain.pdf`. `Florida/`
also has the shapefiles of the radar pixels and basins.

## Red Sea surface temperature

`redsea_sub_gev.rds`: annual maxima 1985-2015 at the 299 grid cells between 22.2 and 27.4 N. The file is a list with

- `Z`: annual maxima on the unit Frechet scale, 31 years (rows) x 299 cells (columns); `u`: the threshold of the spectral likelihood;
- `gev`: the annual maxima of the standardised daily anomalies (`maxima`), the fitted margins (`par`, `xi`) and their covariate;
- `lonlat`, `loc.km`: coordinates of the cells; `sites`: their position among the 1,043 cells.

`redsea.rds`: annual maxima on the unit Frechet scale at all 1,043 grid cells of the Red Sea.

Source: Operational Sea Surface Temperature and Sea Ice Analysis (OSTIA; Donlon et al., 2012, Remote Sensing of Environment 116,
140-158), distributed by the Copernicus Marine Service, https://marine.copernicus.eu.

## Other files

- `sim_inputs.rds`: grid and loading basis of the simulation study.
- `maps_florida.RData`, `maps_RedSea.RData`: background maps.

## Pre-processing

The scripts are `code/application/prep_florida.R`, `code/application/prep_redsea_sst.R` and
`code/application/prep_redsea.R`. They and the raw data are needed only to repeat the pre-processing, the empirical extremal coefficients for Florida, the
score-matching fits and the max-stability test.

## Raw data

The raw data, that is, the complete rainfall and daily temperature series read by these scripts (`data/raw/`), are too large for this
repository. They can be downloaded from the original sources given above, and are also available from the authors upon request.
