# Code of earlier versions

Scripts of the earlier versions of the paper, run from the root of the repository. Most of their input and output files
(`data/raw/`, `data/legacy/`) are too large for GitHub and are not included.

The current paper still uses the truncated extremal-t simulations (`simulation_studies.R`, `simulation_study_pareto_truncT.R`) and the
score-matching fits for Florida (`application_florida_5km_missing.R`).

| Script | Content |
|---|---|
| `simulation.R`, `simulation_2.R`, `simu_Dombry_et_al.R` | simulation of max-stable and r-Pareto processes |
| `exponent_functions.R` | exponent and intensity functions, spectral likelihood |
| `likelihood_inference.R` | full, pairwise and Vecchia likelihoods of max-stable processes |
| `pareto_inference.R` | score matching for r-Pareto processes |
| `simulation_studies.R`, `simulation_studies_comp*.R` | simulation studies with max-stable data |
| `simulation_study_pareto.R`, `simulation_study_pareto_truncT.R` | simulation studies with r-Pareto data |
| `application.R`, `plot_application_RedSea.R` | Red Sea application |
| `application_florida.R`, `plot_application_florida.R` | Florida application, 15-minute data |
| `florida_agg_prep.R` | Florida: hourly totals on blocks of pixels |
| `florida_agg_{screen,fit,tail,twostep,summary}.R` | Florida: choice of the aggregation |
| `application_florida_5km.R`, `plot_application_florida_5km.R` | Florida application, hourly data |
| `application_florida_5km_missing.R`, `plot_application_florida_5km_missing.R`, `florida_missing_table.R` | Florida application, hourly data with dry hours missing |
| `collect_results.R`, `plots.R` | collection of the results, figures |
| `explore.R`, `test.R`, `HR_model_test.R` | exploration and checks |
| `katana*.sh`, `compress_file.{R,sh}` | cluster jobs |
| `revision_trials/` | trials made during the revision that are not used in the paper: free or penalised mean loading, other loading bases |
