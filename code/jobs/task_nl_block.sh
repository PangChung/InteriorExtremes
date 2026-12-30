#!/bin/bash
## One task of the simulation study, block spectral fits only (results/sim_nl_block). The seeds are those of task_nl.sh, so both
## sets of fits use the same data.
##   bash code/jobs/task_nl_block.sh ROOT EXP CASE REPS LOG   (REPS comma-separated)
cd "$1" || exit 1
exec Rscript code/simulation/run_task.R "exp='$2'" case=$3 "reps=c($4)" "methods=c('block_u20','block_u30','block_u100','block5_u30','block5_u100')" "out.dir='results/sim_nl_block'" > "$5" 2>&1
