#!/bin/bash
## Run the lines of a task list in parallel on one machine (without nci-parallel):  bash code/jobs/run_lines.sh FILE NPROC
tr '\n' '\0' < "$1" | xargs -0 -P "$2" -I CMD bash -c CMD
