#!/bin/bash
## PBS jobs of revision_sim_anchorfree.R and revision_application_anchorfree.R:
##   bash code/legacy/revision_trials/revision_gadi_submit.sh {setup | smoke | sim | app | app-table | report}
set -euo pipefail
sub=${1:-help}
if [ "$sub" = help ]; then sed -n '2,32p' "$0"; exit 0; fi
: "${PROJECT:?set PROJECT to your NCI project code, e.g. export PROJECT=ab12}"
QUEUE=${QUEUE:-normal}; R_MODULE=${R_MODULE:-R/4.3.1}; R_LIBS_USER=${R_LIBS_USER:-$HOME/Rlib/${R_MODULE//\//-}}
TAG=${TAG:-gadi}; NREP=${NREP:-300}; CASES=${CASES:-"1 2 3 4 5 6 7 8 9 10 11 12"}
PEN_SCALES=${PEN_SCALES:-"c(1.25,2.5,5,10)"}; APP_PEN=${APP_PEN:-2.5}
SIM_WALL=${SIM_WALL:-08:00:00}; APP_WALL=${APP_WALL:-48:00:00}; SMALL_WALL=${SMALL_WALL:-10:00:00}
REPO=$(pwd); JOBS=$REPO/gadi_jobs
if [ -z "${STORAGE:-}" ]; then                             # file systems the jobs need (home is always mounted)
  case "$REPO" in /scratch/*) p=${REPO#/scratch/}; STORAGE="scratch/${p%%/*}";; /g/data/*) p=${REPO#/g/data/}; STORAGE="gdata/${p%%/*}";; *) STORAGE="scratch/$PROJECT";; esac
fi
[ -f code/legacy/revision_trials/revision_sim_anchorfree.R ] || { echo "run this from the repository root (the directory containing code/ and data/)"; exit 1; }
case "$REPO" in *" "*) echo "the repository path contains spaces; PBS -o paths cannot: move it"; exit 1;; esac
mkdir -p "$JOBS"
load_r() { type module >/dev/null 2>&1 || source /etc/profile.d/modules.sh; module load "$R_MODULE"; export R_LIBS_USER; }
maxh() { local h=${1%%:*}; echo $(( 10#$h - $2 )); }       # max.hours = walltime hours minus a margin

## write_job NAME NCPUS MEM WALLTIME QUEUE COMMAND: writes gadi_jobs/NAME.pbs and prints its path
write_job() {
  local name=$1 ncpus=$2 mem=$3 wall=$4 queue=$5; shift 5; local cmd="$*"
  cat > "$JOBS/$name.pbs" <<EOF
#!/bin/bash
#PBS -P $PROJECT
#PBS -q $queue
#PBS -N $name
#PBS -l ncpus=$ncpus
#PBS -l mem=$mem
#PBS -l walltime=$wall
#PBS -l jobfs=2GB
#PBS -l storage=$STORAGE
#PBS -l wd
#PBS -j oe
#PBS -o $JOBS/$name.pbs.out
type module >/dev/null 2>&1 || source /etc/profile.d/modules.sh
module load $R_MODULE
export R_LIBS_USER=$R_LIBS_USER OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1   # one BLAS thread per forked worker
cd $REPO
echo "\$(date): start on \$(hostname), \$PBS_NCPUS cores, job \$PBS_JOBID" >> $JOBS/$name.log
{ $cmd ; } >> $JOBS/$name.log 2>&1
status=\$?
echo "\$(date): exit status \$status" >> $JOBS/$name.log
if [ \$status -eq 3 ]; then                                    # stopped at max.hours with its state saved: resubmit (at most 5 times)
  n=\$(cat $JOBS/$name.resubmits 2>/dev/null || echo 0)
  if [ \$n -lt 5 ]; then echo \$((n+1)) > $JOBS/$name.resubmits; qsub $JOBS/$name.pbs >> $JOBS/$name.log 2>&1 || echo "resubmission failed: run the subcommand again" >> $JOBS/$name.log
  else echo "5 resubmissions reached: run the subcommand again" >> $JOBS/$name.log; fi
fi
exit \$status
EOF
  echo "$JOBS/$name.pbs"
}
SIM="Rscript code/legacy/revision_trials/revision_sim_anchorfree.R"
APP="Rscript code/legacy/revision_trials/revision_application_anchorfree.R"
report_cmd="$SIM \"phase=2\" \"nrep=$NREP\" \"pen.scales=$PEN_SCALES\" \"stem='data/legacy/revision_sim_anchorfree_$TAG'\" \"fit.files=Sys.glob('data/legacy/revision_sim_anchorfree_${TAG}_c*_fits.RData')\""

case "$sub" in
setup)
  load_r || { echo "module $R_MODULE not found: set R_MODULE (module avail R)"; exit 1; }
  mkdir -p "$R_LIBS_USER"
  Rscript -e 'lib = Sys.getenv("R_LIBS_USER"); if(!requireNamespace("numDeriv", quietly = TRUE)) install.packages("numDeriv", lib = lib, repos = "https://cloud.r-project.org")
    for(p in c("parallel", "numDeriv", "Matrix")) cat(p, as.character(packageVersion(p)), "\n"); cat(R.version.string, "| BLAS:", extSoftVersion()["BLAS"], "\n")'
  for f in data/legacy/revision_sim_anchorfree_inputs.RData data/legacy/florida_agg/hourly_b3.RData data/raw/data_application.RData; do
    if [ -f "$f" ]; then echo "found   $f"; else echo "MISSING $f (required)"; fi; done
  for f in data/legacy/extcoef_application_RedSea_MaxStable.RData data/legacy/application_florida_5km_missing_spectral.RData data/legacy/revision_redsea_freelevel.RData; do
    if [ -f "$f" ]; then echo "found   $f"; else echo "missing $f (optional: empirical Red Sea coefficients / comparison with the anchored fits)"; fi; done
  Rscript -e 'invisible(parse("code/legacy/revision_trials/revision_sim_anchorfree.R")); invisible(parse("code/legacy/revision_trials/revision_application_anchorfree.R")); cat("scripts parse OK\n")'
  ;;
smoke)
  rm -f data/legacy/revision_sim_anchorfree_smoke* data/legacy/revision_application_anchorfree_*_smoke*
  cmd="$SIM \"cases=c(1,9)\" \"nrep=2\" \"pen.scales=2.5\" \"stem='data/legacy/revision_sim_anchorfree_smoke'\" && \
$APP \"app='redsea'\" \"maxit=50\" \"ndir=3\" \"n.polish=1\" \"tag='smoke'\" \"stage=c('fit','se','theta','table','plot')\" && \
$APP \"app='florida'\" \"p.vals=10\" \"maxit=50\" \"ndir=3\" \"n.polish=1\" \"tag='smoke'\" \"stage=c('fit','se','theta','table','plot')\" && \
$APP \"app='florida'\" \"p.vals=1\" \"tag='smoke'\" \"stage='none'\""
  rm -f "$JOBS/smoke.log"; f=$(write_job smoke 12 47GB 01:30:00 express "$cmd"); qsub "$f"
  echo "submitted $f; log: $JOBS/smoke.log (estimates from maxit = 50 are not converged; only the pipeline and the timings matter)"
  ;;
sim)
  deps=""
  for c in $CASES; do cc=$(printf %02d "$c")
    cmd="$SIM \"cases=$c\" \"nrep=$NREP\" \"pen.scales=$PEN_SCALES\" \"stem='data/legacy/revision_sim_anchorfree_${TAG}_c$cc'\" \"phase=0:1\" \"max.hours=$(maxh "$SIM_WALL" 1)\""
    f=$(write_job "sim_${TAG}_c$cc" 48 190GB "$SIM_WALL" "$QUEUE" "$cmd"); rm -f "$JOBS/sim_${TAG}_c$cc.resubmits"
    id=$(qsub "$f"); deps="$deps:$id"; echo "case $c: $id"; done
  f=$(write_job "sim_${TAG}_report" 4 16GB 02:00:00 "$QUEUE" "$report_cmd"); id=$(qsub -W "depend=afterany$deps" "$f")
  echo "report: $id (runs when the case jobs end; output gadi_jobs/sim_${TAG}_report.log, data/legacy/revision_sim_anchorfree_${TAG}_boxplots.pdf)"
  ;;
report)
  f=$(write_job "sim_${TAG}_report" 4 16GB 02:00:00 "$QUEUE" "$report_cmd"); qsub "$f"
  ;;
app)
  f=$(write_job "app_${TAG}_florida_p1" 48 190GB "$APP_WALL" "$QUEUE" \
      "$APP \"app='florida'\" \"p.vals=1\" \"pen.scale=$APP_PEN\" \"tag='$TAG'\" \"max.hours=$(maxh "$APP_WALL" 4)\""); rm -f "${f%.pbs}.resubmits"; echo "Florida p = 1: $(qsub "$f")"
  f=$(write_job "app_${TAG}_florida_p10_pInf" 12 47GB "$SMALL_WALL" "$QUEUE" \
      "$APP \"app='florida'\" \"p.vals=c(10,Inf)\" \"pen.scale=$APP_PEN\" \"tag='$TAG'\" \"max.hours=$(maxh "$SMALL_WALL" 1)\""); rm -f "${f%.pbs}.resubmits"; echo "Florida p = 10, Inf: $(qsub "$f")"
  f=$(write_job "app_${TAG}_redsea" 12 47GB "$SMALL_WALL" "$QUEUE" \
      "$APP \"app='redsea'\" \"pen.scale=$APP_PEN\" \"tag='$TAG'\" \"max.hours=$(maxh "$SMALL_WALL" 1)\""); rm -f "${f%.pbs}.resubmits"; echo "Red Sea: $(qsub "$f")"
  ;;
app-table)
  load_r
  for a in florida redsea; do $APP "app='$a'" "pen.scale=$APP_PEN" "tag='$TAG'" "ncores=2" "stage=c('table','plot')"; done 2>&1 | tee "$JOBS/app_${TAG}_table.log"
  ;;
*) echo "unknown subcommand '$sub' (setup | smoke | sim | report | app | app-table | help)"; exit 1;;
esac
