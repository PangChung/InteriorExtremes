# InteriorExtremes

Code and data for the paper *Fast spectral inference for max-stable and r-Pareto processes with absolutely continuous exponent
measures* by Peng Zhong, Scott A. Sisson and Boris Béranger.

## Structure

| Folder | Content |
|---|---|
| `code/R/` | functions: skewed Brown-Resnick model, simulation, likelihoods, score matching, optimisation |
| `code/simulation/` | simulation study: design, fits, tables and figures |
| `code/truncated_t/` | truncated extremal-t model: functions, simulation study and figures |
| `code/application/` | Florida rainfall and Red Sea temperature applications: data preparation, fits, tables and figures |
| `code/jobs/` | job scripts for a PBS cluster |
| `code/tests/` | numerical checks of the functions |
| `data/` | the pre-processed data of the two applications (see its `README.md`) |
| `results/` | fitted models and collected simulation estimates, from which the figures and tables are made |
| `figures/paper/` | figures of the paper and the supplement |

All scripts are run from the root of the repository, for example `Rscript code/simulation/plot_simulation.R`. The first lines of each
script describe its purpose, inputs and outputs.

## Reproducing the figures and tables

```
Rscript code/make_figures.R
```

redraws all figures and rewrites the tables from the files in `data/` and `results/`; no model is refitted.

| Figure or table | Script |
|---|---|
| Figures 1(a), 2 | `code/simulation/plot_illustrations.R` |
| Figures 1(b), 5; Supplement Figure 3 | `code/truncated_t/plot_truncated_t.R` |
| Figures 3, 4, 6, 7; Supplement Figures 2, 6, 7, 8 | `code/simulation/plot_simulation.R` |
| Supplement Figure 1 | `code/simulation/plot_br.R` |
| Figures 8, 9; Supplement Figures 4, 5, 9 | `code/application/extcoef_fitted.R`, then `code/application/plot_extcoef_maps.R` |
| Table 1 | `code/simulation/acceptance_rates.R` |
| Tables 2, 3; Supplement Tables 2, 3, 4 | `code/application/tables_application.R` |
| Supplement Table 1 | `code/simulation/tables_simulation.R` |
| Supplement Table 5, constant c_B | `code/simulation/overwriting_constant.R` |
| Max-stability test of the Red Sea data | `code/application/koh_test.R` (needs the daily temperatures, not in the repository) |

## Repeating the simulations and fits

The models of the two applications are fitted by `code/application/fit_models.R`, for example

```
Rscript code/application/fit_models.R "app='redsea'" "lik='block'" ncores=12
```

The simulation study has 300 replicates per case and needs a cluster (`code/jobs/submit.sh`); a single replicate runs on a laptop:

```
Rscript code/simulation/run_task.R "exp='E2'" case=5 reps=1
```

The output of the individual replicates is not stored in the repository; `code/simulation/collect.R` turns it into
`results/sim_estimates.csv.gz`, which has one row per fit. The same holds for the simulations of the truncated extremal-t model
(`code/truncated_t/simulation_studies.R` and `code/truncated_t/simulation_study_pareto_truncT.R`).

## Software

R (version 4.3 or later) with the packages numDeriv, mvtnorm, mgcv, Matrix, matrixStats, ggplot2, patchwork, tidyr, gridExtra, ggpubr,
directlabels, colorspace, isoband, sf and mev; ggmap for the background of the maps. The scripts in `code/truncated_t/` also use
evd, partitions, Rfast and TruncatedNormal.
