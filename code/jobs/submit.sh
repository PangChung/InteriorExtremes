#!/bin/bash
## Submit the simulation study and the applications to a PBS cluster (written for Gadi, NCI). Run from the repository root:
##   export PROJECT=<NCI project code>
##   bash code/jobs/submit.sh setup             install numDeriv and mvtnorm, run code/tests/checks.R
##   bash code/jobs/submit.sh simulation        E1-E3: spectral, pairwise and score-matching fits         -> results/sim_nl
##   bash code/jobs/submit.sh simulation_block  E1, E2: block spectral fits                               -> results/sim_nl_block
##   bash code/jobs/submit.sh simulation_br     Brown-Resnick study of Supplement E.3                     -> results/sim_br
##   bash code/jobs/submit.sh florida           Florida, p = 1, 10, Inf                                   -> results/florida
##   bash code/jobs/submit.sh redsea_checks     Red Sea: block size, stability and timing fits            -> results/redsea_checks
##   bash code/jobs/submit.sh redsea            Red Sea: spectral, block spectral and pairwise fits       -> results/redsea
##   bash code/jobs/submit.sh status            finished replicates and queued jobs
## Run redsea_checks before redsea, which reads the block size chosen there. Application jobs stop before their walltime (exit
## status 3) and resubmit themselves, at most 5 times. Finished work is skipped. The defaults of the settings are given below.
set -euo pipefail
sub=${1:-help}
if [ "$sub" = help ]; then sed -n '2,/^set -euo/{/^##/p;}' "$0"; exit 0; fi
: "${PROJECT:?set PROJECT to your NCI project code, e.g. export PROJECT=ab12}"
QUEUE=${QUEUE:-normal}; R_MODULE=${R_MODULE:-R/4.3.1}; R_LIBS_USER=${R_LIBS_USER:-$HOME/Rlib/${R_MODULE//\//-}}
NODES=${NODES:-4}; SIM_WALL=${SIM_WALL:-12:00:00}; EXPS=${EXPS:-"E1 E2 E3"}
NODES_E1=${NODES_E1:-7}; NODES_E2=${NODES_E2:-2}; NODES_E3=${NODES_E3:-3}; WALL_E1=${WALL_E1:-05:00:00}; WALL_E2=${WALL_E2:-04:00:00}; WALL_E3=${WALL_E3:-04:00:00}
TASK_TIMEOUT=${TASK_TIMEOUT:-21600}; BLOCK=${BLOCK:-5}
APP_WALL=${APP_WALL:-24:00:00}; SMALL_WALL=${SMALL_WALL:-12:00:00}; KS_SUB=${KS_SUB:-"5 7"}
ROOT=$(pwd); JOBS=$ROOT/code/jobs/pbs; mkdir -p "$JOBS" logs
[ -f code/R/model.R ] && [ -f code/simulation/run_task.R ] || { echo "run this from the repository root"; exit 1; }
case "$ROOT" in *" "*) echo "the path contains spaces"; exit 1;; esac
if [ -z "${STORAGE:-}" ]; then
  case "$ROOT" in /scratch/*) p=${ROOT#/scratch/}; STORAGE="scratch/${p%%/*}";; /g/data/*) p=${ROOT#/g/data/}; STORAGE="gdata/${p%%/*}";; *) STORAGE="scratch/$PROJECT";; esac
fi
load_r() { type module >/dev/null 2>&1 || source /etc/profile.d/modules.sh; module load "$R_MODULE"; export R_LIBS_USER; }
maxh() { local h=${1%%:*}; echo $(( 10#$h - $2 )); }        # stop this many hours before the walltime

## write_job NAME NCPUS MEM WALL QUEUE RESUBMIT COMMAND: write code/jobs/pbs/NAME.pbs
## NEXT_JOBS (optional): .pbs files submitted when COMMAND succeeds
write_job() {
  local name=$1 ncpus=$2 mem=$3 wall=$4 queue=$5 resub=$6; shift 6; local cmd="$*" next="${NEXT_JOBS:-}"
  cat > "$JOBS/$name.pbs" <<EOF
#!/bin/bash
#PBS -P $PROJECT
#PBS -q $queue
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
export R_LIBS_USER=$R_LIBS_USER OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_PROC_BIND=false   # one BLAS thread per process
## OMP_PROC_BIND=false: otherwise all forked workers are bound to one core
export JOB_START=\$(date +%s)                                   # max.hours counts from the start of the job
cd $ROOT
echo "\$(date): start on \$(hostname), \$PBS_NCPUS cores, job \$PBS_JOBID" >> logs/$name.log
{ $cmd ; } >> logs/$name.log 2>&1
status=\$?
echo "\$(date): exit status \$status" >> logs/$name.log
if [ "$resub" = yes ] && [ \$status -eq 3 ]; then
  n=\$(cat $JOBS/$name.resubmits 2>/dev/null || echo 0)
  if [ \$n -lt 5 ]; then echo \$((n+1)) > $JOBS/$name.resubmits; qsub $JOBS/$name.pbs >> logs/$name.log 2>&1 || echo "resubmission failed: run the subcommand again" >> logs/$name.log
  else echo "5 resubmissions reached: run the subcommand again" >> logs/$name.log; fi
fi
if [ \$status -eq 0 ]; then for nf in $next; do echo "submitting \$nf: \$(qsub \$nf 2>&1)" >> logs/$name.log; done; fi
exit \$status
EOF
  echo "$JOBS/$name.pbs"
}
APP="Rscript code/application/run_app.R"

case "$sub" in
setup)
  load_r || { echo "module $R_MODULE not found: set R_MODULE (module avail R)"; exit 1; }
  mkdir -p "$R_LIBS_USER"
  ## compiled packages need the Intel compiler on Gadi
  module load intel-compiler 2>/dev/null || echo "intel-compiler module not loaded: mvtnorm may fail to compile (optional)"
  Rscript -e 'lib = Sys.getenv("R_LIBS_USER"); for(p in c("numDeriv", "mvtnorm")) if(!requireNamespace(p, quietly = TRUE)) install.packages(p, lib = lib, repos = "https://cloud.r-project.org")
    for(p in c("parallel", "numDeriv", "mvtnorm")) cat(p, if(requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "NOT INSTALLED", "\n")
    if(!requireNamespace("numDeriv", quietly = TRUE)) stop("numDeriv is required"); cat(R.version.string, "| BLAS:", extSoftVersion()["BLAS"], "\n")'
  for f in data/sim_inputs.rds data/florida.rds data/redsea_sub_gev.rds; do [ -f "$f" ] && echo "found   $f" || echo "MISSING $f"; done
  module avail nci-parallel 2>&1 | grep -q nci-parallel && echo "nci-parallel module available" || echo "nci-parallel not found (needed for the simulations)"
  OMP_NUM_THREADS=1 Rscript code/tests/checks.R
  ;;
simulation)
  ## one job per experiment in EXPS
  load_r; mkdir -p logs/sim_nl results/sim_nl
  for ex in $EXPS; do tf=code/jobs/sim_tasks_nl_$ex.txt
    Rscript code/simulation/make_tasks.R "exps='$ex'" block=$BLOCK "root='$ROOT'" "file='$tf'" "out.dir='results/sim_nl'" "log.dir='logs/sim_nl'" "task='code/jobs/task_nl.sh'"
    ntask=$(wc -l < $tf); [ "$ntask" -gt 0 ] || { echo "$ex: nothing to run"; continue; }
    nv=NODES_$ex; nodes=${!nv:-$NODES}; wv=WALL_$ex; wall=${!wv:-$SIM_WALL}
    cmd="module load nci-parallel/1.0.0a && mpirun -np \$PBS_NCPUS --map-by ppr:12:NUMA:PE=1 nci-parallel --input-file $ROOT/$tf --timeout $TASK_TIMEOUT"
    f=$(write_job sim_nl_$ex $((48*nodes)) $((190*nodes))GB "$wall" "$QUEUE" no "$cmd"); echo "$ex ($ntask tasks, $nodes nodes, $wall): $(qsub "$f")"
  done
  echo "when simulation and simulation_block are finished: Rscript code/simulation/collect.R"
  ;;
florida)
  ## BR and sBR fits with the thin-plate loading of rank 14, then standard errors
  mkdir -p results/florida
  for a in "1 48 190GB $APP_WALL 2" "10 12 47GB $SMALL_WALL 1" "Inf 12 47GB $SMALL_WALL 1"; do set -- $a
    cmd="$APP \"app='florida'\" p=$1 k=14 ncores=$2 \"stage=c('br','sbr','se')\" \"out.dir='results/florida'\" max.hours=$(maxh "$4" $5)"
    f=$(write_job florida_p$1 $2 $3 "$4" "$QUEUE" yes "$cmd"); rm -f "${f%.pbs}.resubmits"; echo "florida_p$1: $(qsub "$f")"; done
  echo "when finished: Rscript code/application/tables_application.R (with results/redsea)"
  ;;
simulation_block)
  load_r; mkdir -p logs/sim_nl_block results/sim_nl_block; tf=code/jobs/sim_tasks_nl_block.txt
  Rscript code/simulation/make_tasks.R "exps=c('E1','E2')" block=$BLOCK "root='$ROOT'" "file='$tf'" "out.dir='results/sim_nl_block'" "log.dir='logs/sim_nl_block'" "task='code/jobs/task_nl_block.sh'"
  ntask=$(wc -l < $tf); [ "$ntask" -gt 0 ] || { echo "nothing to run"; exit 0; }
  nodes=${NODES_BLOCK:-1}; wall=${WALL_BLOCK:-03:00:00}
  cmd="module load nci-parallel/1.0.0a && mpirun -np \$PBS_NCPUS --map-by ppr:12:NUMA:PE=1 nci-parallel --input-file $ROOT/$tf --timeout $TASK_TIMEOUT"
  f=$(write_job sim_nl_block $((48*nodes)) $((190*nodes))GB "$wall" "$QUEUE" no "$cmd"); echo "simulation_block ($ntask tasks, $nodes nodes, $wall): $(qsub "$f")"
  echo "when simulation and simulation_block are finished: Rscript code/simulation/collect.R; Rscript code/simulation/compare_block.R"
  ;;
redsea_checks)
  ## one job per likelihood in SUB_LIKS
  SUB_DATA=${SUB_DATA:-data/redsea_sub_gev.rds}; wall=${SUB_WALL:-06:00:00}; mh=$(maxh "$wall" 1); mkdir -p results/redsea_checks
  sarg="\"app='redsea'\" \"data='$SUB_DATA'\" \"out.dir='results/redsea_checks'\" \"select='loo'\""
  ## block size and threshold by code/application/block_size.R, then the fits with that choice
  sbase=$(basename "$SUB_DATA" .rds); cf=results/redsea_checks/${sbase}_blocksize.rds
  bs="Rscript -e 'f = \"$cf\"; q(status = if(file.exists(f) && isTRUE(readRDS(f)\$choice\$overlap)) 0 else 1)' || Rscript code/application/block_size.R \"data='$SUB_DATA'\" k=5 ncores=12 \"fit.dir='results/redsea_checks'\" \"out='$cf'\""
  for a in "spectral|" "block|\"lik='block'\" tile.km=0 \"choice='$cf'\"" "pairwise|\"lik='pairwise'\" pair.km=50"; do lab=${a%%|*}; larg=${a#*|}; case " ${SUB_LIKS:-spectral block pairwise} " in *" $lab "*) ;; *) continue;; esac
    pre=""; if [ "$lab" = block ]; then pre="$bs && "; fi
    cmd="$pre( for k in $KS_SUB; do $APP $sarg $larg k=\$k ncores=12 \"stage=c('br','sbr','limit','se','loo')\" max.hours=$mh || exit \$?; done ) && $APP $sarg $larg k=0 ncores=12 \"stage='theta'\" max.hours=$mh"
    f=$(write_job redsea_checks_$lab 12 47GB "$wall" "$QUEUE" yes "$cmd"); rm -f "${f%.pbs}.resubmits"; echo "redsea_checks_$lab: $(qsub "$f")"; done
  ;;
redsea)
  ## graph-Laplacian loading with 20 functions, 5 starts
  wall=${MEAN_WALL:-16:00:00}; mh=$(maxh "$wall" 1); mkdir -p results/redsea
  for a in "spectral|" "block|\"lik='block'\" tile.km=0 \"choice='results/redsea_checks/redsea_sub_gev_blocksize.rds'\"" "pairwise|\"lik='pairwise'\" pair.km=50"; do lab=${a%%|*}; larg=${a#*|}
    cmd="$APP \"app='redsea'\" \"data='data/redsea_sub_gev.rds'\" \"basis='lap'\" k=20 nseed=5 \"out.dir='results/redsea'\" $larg ncores=12 \"stage=c('br','sbr','se','loo')\" max.hours=$mh"
    f=$(write_job redsea_$lab 12 47GB "$wall" "$QUEUE" yes "$cmd"); rm -f "${f%.pbs}.resubmits"; echo "redsea_$lab: $(qsub "$f")"; done
  ;;
simulation_br)
  load_r; mkdir -p logs/sim_br results/sim_br; tf=code/jobs/sim_tasks_br.txt; : > $tf; per=${BR_PER_TASK:-3}
  for c in 1 2 3 4 5 6; do for s in $(seq 1 $per 300); do e=$((s + per - 1)); [ $e -le 300 ] || e=300; miss=0
      for r in $(seq $s $e); do [ -f "$(printf 'results/sim_br/BR_c%02d_r%03d.rds' $c $r)" ] || miss=1; done
      [ $miss -eq 1 ] && echo "bash $ROOT/code/jobs/task_br.sh $ROOT $c $(seq -s, $s $e) $ROOT/logs/sim_br/BR_c${c}_r${s}-${e}.log" >> $tf; done; done
  ntask=$(wc -l < $tf); [ "$ntask" -gt 0 ] || { echo "simulation_br: nothing to run"; exit 0; }
  ## SPLIT_BR jobs of NCPUS_BR cores each
  nc=${NCPUS_BR:-48}; nsplit=${SPLIT_BR:-1}; wall=${WALL_BR:-05:00:00}
  for k in $(seq 1 $nsplit); do tk=code/jobs/sim_tasks_br_$k.txt; awk -v n=$nsplit -v k=$k '(NR - 1) % n == k - 1' $tf > $tk
    map="--map-by ppr:12:NUMA:PE=1"; [ $((nc % 48)) -eq 0 ] || map="--bind-to none"
    cmd="module load nci-parallel/1.0.0a && mpirun -np \$PBS_NCPUS $map nci-parallel --input-file $ROOT/$tk --timeout $TASK_TIMEOUT"
    f=$(write_job sim_br_$k $nc $((nc*190/48))GB "$wall" "$QUEUE" no "$cmd"); echo "br part $k ($(wc -l < $tk) tasks, $nc cores, $wall): $(qsub "$f")"; done
  echo "when finished: Rscript code/simulation/plot_br.R"
  ;;
status)
  for e in E1 E2 E3; do echo "$e: $(ls results/sim_nl/$e 2>/dev/null | wc -l) replicate files (results/sim_nl)"; done
  for e in E1 E2; do echo "$e: $(ls results/sim_nl_block/$e 2>/dev/null | wc -l) replicate files (results/sim_nl_block)"; done
  echo "BR: $(ls results/sim_br 2>/dev/null | wc -l) replicate files (results/sim_br)"
  echo "expected: E1 300, E2 3600, E3 7200, BR 1800"; qstat -u "$USER" 2>/dev/null || true
  ;;
*) echo "unknown subcommand '$sub' (setup | simulation | simulation_block | simulation_br | florida | redsea_checks | redsea | status | help)"; exit 1;;
esac
