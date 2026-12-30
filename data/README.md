# Data

The files used for the model fits of the paper, after pre-processing.

## Florida rainfall

`florida.rds`: hourly rainfall for the Tampa Bay area, wet seasons (June-September) 1995-2019, averaged over 486 blocks of 3 x 3 radar
pixels (about 5.7 x 6.0 km) and transformed to the unit Pareto scale at each block. The file is a list with

- `X`: the 2,850 hours used in the fits (rows) at the 486 blocks (columns); 0 = dry, treated as missing;
- `hours`: their position among the 57,000 hours; `sel`: the rows used for each risk functional r_p in `p.vals`; `u`: the thresholds;
- `loc.km`: block centres in km, centred at the median;
- `bases.nl`: loading bases; `emp.ref`, `emp.pairs`: empirical extremal coefficients from all hours.

Source: "Bayesian radar rainfall" (radar rainfall adjusted to rain gauges, pixels of 2 km, 15-minute time steps),
https://www.integratedhydrologicmodel.org/Publications; description and disclaimer in `Florida/Readme_BayesianRadarRain.pdf`. `Florida/`
also has the shapefiles of the radar pixels and basins.

## Red Sea surface temperature

`redsea_sub_gev.rds`: annual maxima 1985-2015 at the 299 grid cells between 22.2 and 27.4 N. The file is a list with

- `Z`: annual maxima on the unit Frechet scale, 31 years (rows) x 299 cells (columns); `X`, `events`: the years used by the spectral likelihood;
- `gev`: the annual maxima of the standardised daily anomalies (`maxima`), the fitted margins (`par`, `xi`) and their covariate;
- `lonlat`, `loc.km`: coordinates of the cells; `emp.ref`, `emp.pairs`: empirical extremal coefficients.

`redsea.rds`: annual maxima on the unit Frechet scale at all 1,043 grid cells of the Red Sea, in a similar format.

Source: Operational Sea Surface Temperature and Sea Ice Analysis (OSTIA; Donlon et al., 2012, Remote Sensing of Environment 116,
140-158), distributed by the Copernicus Marine Service, https://marine.copernicus.eu.

## Other files

- `sim_inputs.rds`: grid and loading basis of the simulation study.
- `maps_florida.RData`, `maps_RedSea.RData`: background maps.
- `legacy/`: Florida fits of an earlier version, which provide the score-matching estimates.

## Pre-processing

The scripts are `code/legacy/florida_agg_prep.R`, `code/application/prep_data.R`, `code/application/prep_redsea_sst.R` and
`code/application/prep_redsea_sub.R`. Their inputs, the complete hourly rainfall and daily temperature series (`data/raw/`), are not in the
repository because of their size. They are needed only to repeat the pre-processing, the empirical extremal coefficients for Florida, the
score-matching fits and the max-stability test.
