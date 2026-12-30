#!/bin/bash
## PBS jobs of par_florida_p1.R:  bash par_florida_p1.sh {fits | dispatch | merge | status}
set -euo pipefail
sub=${1:-status}
: "${PROJECT:?export PROJECT=<project>}"
QUEUE=${QUEUE:-normal}; R_MODULE=${R_MODULE:-R/4.3.1}; R_LIBS_USER=${R_LIBS_USER:-$HOME/Rlib/${R_MODULE//\//-}}
ROOT=$(pwd); JOBS=$ROOT/pbs/jobs; PAR=results/par; APP="Rscript code/application/run_app.R"
[ -f code/application/run_app.R ] && [ -f code/legacy/revision_trials/par_florida_p1.R ] || { echo "run this from the repository root"; exit 1; }
case "$ROOT" in /scratch/*) p=${ROOT#/scratch/}; STORAGE=${STORAGE:-scratch/${p%%/*}};; *) STORAGE=${STORAGE:-scratch/$PROJECT};; esac
mkdir -p "$JOBS" logs "$PAR"
load_r() { type module >/dev/null 2>&1 || source /etc/profile.d/modules.sh; module load "$R_MODULE"; export R_LIBS_USER; }

## par_job NAME NCPUS MEM WALL ON_SUCCESS COMMAND: write code/jobs/jobs/NAME.pbs (as write_job in code/jobs/submit.sh: resubmits itself on
## exit status 3, at most 5 times; runs ON_SUCCESS after exit status 0) and submit it
par_job() {
  local name=$1 ncpus=$2 mem=$3 wall=$4 after=$5; shift 5; local cmd="$*" id; rm -f "$JOBS/$name.resubmits"
  cat > "$JOBS/$name.pbs" <<EOF
#!/bin/bash
#PBS -P $PROJECT
#PBS -q $QUEUE
#PBS -N $name
#PBS -l ncpus=$ncpus
#PBS -l mem=$mem
#PBS -l walltime=$wall
#PBS -l jobfs=4GB
#PBS -l storage=$STORAGE
#PBS -l wd
#PBS -j oe
#PBS -o $JOBS/$name.out
type module >/dev/null 2>&1 || source /etc/profile.d/modules.sh
module load $R_MODULE
export PROJECT=$PROJECT QUEUE=$QUEUE R_LIBS_USER=$R_LIBS_USER OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_PROC_BIND=false
export JOB_START=\$(date +%s)
cd $ROOT
echo "\$(date): start on \$(hostname), \$PBS_NCPUS cores, job \$PBS_JOBID" >> logs/$name.log
{ $cmd ; } >> logs/$name.log 2>&1
status=\$?
echo "\$(date): exit status \$status" >> logs/$name.log
if [ \$status -eq 3 ]; then
  n=\$(cat $JOBS/$name.resubmits 2>/dev/null || echo 0)
  if [ \$n -lt 5 ]; then echo \$((n+1)) > $JOBS/$name.resubmits; qsub $JOBS/$name.pbs >> logs/$name.log 2>&1 || echo "resubmission failed" >> logs/$name.log
  else echo "5 resubmissions reached" >> logs/$name.log; fi
fi
if [ \$status -eq 0 ] && [ -n "$after" ]; then $after >> logs/$name.log 2>&1; fi
exit \$status
EOF
  id=$(qsub "$JOBS/$name.pbs") || { echo "$name: qsub failed"; return 1; }; echo "$name: $id"
}

case "$sub" in
fits)
  for t in sbr limit; do d=$PAR/k12_$t; mkdir -p "$d"
    [ -f "$d/florida_p1_k3.rds" ] || cp results/legacy/app/florida_p1_k3.rds "$d/"        # run_app.R copies the BR fit from it
    par_job fp1_k12_$t 48 190GB 24:00:00 "bash code/legacy/revision_trials/par_florida_p1.sh dispatch" \
      "$APP \"app='florida'\" p=1 k=12 ncores=48 \"stage=c('br','$t')\" \"out.dir='$d'\" max.hours=22"; done
  ;;
dispatch)
  mkdir "$PAR/.lock" 2>/dev/null || { echo "dispatch already running"; exit 0; }
  trap 'rmdir "$PAR/.lock"' EXIT
  load_r; set +e; Rscript code/legacy/revision_trials/par_florida_p1.R "mode='dispatch'" > "$PAR/dispatch.txt"; st=$?; set -e
  [ $st -eq 2 ] && { echo "dispatch: the other k = 12 fit has not finished; it dispatches when it does"; exit 0; }
  [ $st -eq 0 ] || exit $st
  while read -r what i k x dir od; do
    [ -f "$od/.submitted" ] && continue
    if [ "$what" = profile ]; then
      par_job fp1_prof_$i 12 47GB 08:00:00 "" \
        "$APP \"app='florida'\" p=1 k=$k ncores=12 \"stage='profile'\" \"dir='$dir'\" \"grid=c($x)\" \"out.dir='$od'\" max.hours=7" && touch "$od/.submitted"
    else
      par_job fp1_se 48 190GB 06:00:00 "" \
        "$APP \"app='florida'\" p=1 k=$k ncores=48 \"stage=c('se','theta')\" \"out.dir='$od'\" max.hours=5" && touch "$od/.submitted"
    fi
  done < "$PAR/dispatch.txt"
  ;;
merge)
  load_r; Rscript code/legacy/revision_trials/par_florida_p1.R "mode='merge'"; Rscript code/legacy/revision_trials/collect_app.R "in.dir='results/legacy/app_final'"
  ;;
status)
  qstat -u "$USER" 2>/dev/null || true
  for f in logs/fp1_*.log; do if [ -f "$f" ]; then echo "== $f: $(tail -n 1 "$f")"; fi; done
  [ -s "$PAR/dispatch.txt" ] && echo "dispatched: $(wc -l < "$PAR/dispatch.txt") jobs" || true
  ;;
*) echo "unknown subcommand '$sub' (fits | dispatch | merge | status)"; exit 1;;
esac
