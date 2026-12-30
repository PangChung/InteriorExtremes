## Grid and loading basis of the simulation study, data/sim_inputs.rds.
##   Rscript code/simulation/prep_simulation.R
source("code/R/basis.R"); coord = as.matrix(expand.grid(1:15, 1:15)); saveRDS(list(coord = coord, basis = thin.plate(coord, 7)), "data/sim_inputs.rds")
