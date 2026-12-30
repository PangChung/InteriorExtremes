## Projected computing cost of the full runs from a short test job.
source("code/R/utils.R"); source("code/R/model.R"); source("code/simulation/design.R")
A = parse.args(list(su.per.core.hour = 2, profile.points = 19, smoke.dir = "results/smoke", log = "logs/smoke.log"))
R = lapply(list.files(A$smoke.dir, pattern = "_r[0-9]+\\.rds$", recursive = TRUE, full.names = TRUE), readRDS)
rep.sec = function(r) r$info$sim.sec + sum(sapply(r$fits, `[[`, "sec"))
sec = sapply(R, rep.sec); key = sapply(R, function(r) if(r$exp == "E3") paste0("E3_p", r$p) else r$exp); names(sec) = key
ev.spec = median(unlist(lapply(R, function(r) sapply(r$fits, `[[`, "evals"))))
pt = readRDS(file.path(A$smoke.dir, "pairwise_time.rds"))$sec; e2 = R[[which(key == "E2")[1]]]
e1.rep = e2$info$sim.sec/4 + e2$fits[[1]]$sec + ev.spec*pt                 # n = 500 simulation, spectral fit, pairwise fit
ch = c(E1 = 300*e1.rep, E2 = 3600*sec[["E2"]], E3 = 3600*(sec[["E3_p1"]] + sec[["E3_p3"]]))/3600
logf("simulation, core-hours: %s; total %.0f core-h = %.0f SU (median %d evaluations per fit; pairwise %.2f s per evaluation)",
     paste(sprintf("%s %.0f", names(ch), ch), collapse = ", "), sum(ch), A$su.per.core.hour*sum(ch), as.integer(ev.spec), pt)
L = readLines(A$log); t = as.numeric(sub(".*evaluation: ([0-9.]+) s.*", "\\1", grep("one likelihood evaluation", L, value = TRUE)))
fl = grep("==== florida_p1_k", L); if(length(t) >= 2 && length(fl) >= 2){
    c12 = t[1]*12; c6 = t[2]*6;                                               # smoke order: p = 1 on 12, then 6 cores
    c48 = c12*(c12/c6)^2                        # core-seconds per evaluation; extrapolated to 48 cores
    evals = 2*400 + 2*ev.spec + A$profile.points*1500 + 600            # BR, sBR + limit, profile points, standard errors
    logf("Florida p = 1: %.1f core-s per evaluation on 12 cores (%.1f on 6; extrapolated %.1f on 48); ~%d evaluations -> ~%.0f core-h = %.0f SU on 48 cores",
         c12, c6, c48, as.integer(evals), evals*c48/3600, A$su.per.core.hour*evals*c48/3600) }
