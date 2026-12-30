## Redraw all figures of the paper and the supplement and rewrite the tables, from the data and estimates in the repository.
##   Rscript code/make_figures.R        (about one minute)
steps = c("simulation/plot_illustrations.R",      # Figures 1(a), 2
          "simulation/plot_truncated_t.R",        # Figures 1(b), 5, supplement
          "simulation/plot_simulation.R",         # Figures 3, 4, 6, 7, supplement
          "simulation/plot_br.R",                 # supplement
          "simulation/tables_simulation.R",
          "application/extcoef_empirical.R",
          "application/extcoef_fitted.R",
          "application/plot_extcoef_maps.R",      # Figures 8, 9, supplement
          "application/tables_application.R",
          "application/stability_br.R",
          "application/tables_redsea_checks.R",
          "application/redsea_theta_by_lag.R")
for(s in steps){ cat("====", s, "\n"); if(system2("Rscript", file.path("code", s)) != 0) stop(s, " failed") }
