#!/bin/bash
## One task of the Brown-Resnick study:  bash code/jobs/task_br.sh ROOT CASE REPS LOG   (REPS comma-separated)
cd "$1" || exit 1
exec Rscript code/simulation/run_br.R case=$2 "reps=c($3)" > "$4" 2>&1
