#!/bin/bash
## One simulation task with an estimated mean loading:  bash task.sh ROOT EXP CASE REPS LOG [P]
cd "$1" || exit 1
exec Rscript code/simulation/run_task.R "exp='$2'" case=$3 "reps=c($4)" ${6:+p=$6} "out.dir='results/sim'" > "$5" 2>&1
