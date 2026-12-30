#!/bin/bash
## One task of the simulation study, all methods except the block fits (results/sim_nl):
##   bash code/jobs/task_nl.sh ROOT EXP CASE REPS LOG [P]   (REPS comma-separated; P: risk functional, E3 only)
cd "$1" || exit 1
exec Rscript code/simulation/run_task.R "exp='$2'" case=$3 "reps=c($4)" ${6:+p=$6} "methods=c('spectral_u30','spectral_u100','pairwise','spectral','score')" "out.dir='results/sim_nl'" > "$5" 2>&1
