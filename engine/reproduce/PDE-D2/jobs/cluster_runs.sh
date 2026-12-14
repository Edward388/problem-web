#!/bin/bash
# Cluster runs behind PDE-D2 (numpy only; N = 4096-8192 needs up to 80 GB and hours). NOT laptop runs.
# Run from engine/reproduce/PDE-D2/src with the shared solver on the path:  export PYTHONPATH=../../PDE-N2/src
# Usage: bash ../jobs/cluster_runs.sh STEP       STEP in: profiles | dynamics | rung | analysis
# Original jobs (2026-12-13): a6_pdeD2 (32 CPUs), a6_pdeD2b (8 CPUs), a6_pder (32 CPUs).
set -e
PY=${PY:-python3}
export PYTHONPATH=${PYTHONPATH:-../../PDE-N2/src}
mkdir -p log d2 dyn
case "$1" in
  profiles)  # beta_0(a) on asymmetric log grids: resolution N = 1024-8192 and truncation [-Ll, Lr]
             export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
             { for t in "1024 30 70" "2048 30 70" "4096 30 70" "4096 25 55" "4096 40 90" "4096 30 110"; do echo "-1 $t"; done
               for a in -2 -1.5 -0.75 -0.5 -0.25; do L=90; [ $a = -2 ] && L=110; echo "$a 2048 30 $L"; echo "$a 4096 30 $L"; done; } |
               xargs -P ${NPAR:-24} -L 1 bash -c "$PY d2prof.py \$0 \$1 \$2 \$3 > log/d2_\$0_\$1_\$2_\$3.txt 2>&1"
             OMP_NUM_THREADS=8 $PY d2prof.py -1 8192 30 70 > log/d2_8192a.txt 2>&1
             OMP_NUM_THREADS=8 $PY d2prof.py -1 8192 40 100 > log/d2_8192b.txt 2>&1 ;;
  dynamics)  # time evolution (dynamic rescaling) from theta_0 = 1/(1+x^2); beta_dyn(tau) -> beta_0
             export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
             for a in -1.5 -1 -0.75 -0.5 -0.25; do $PY dynres.py $a 4096 60 110 35 0.005 > log/dyn_$a.txt 2>&1 & done
             $PY dynres.py -1 8192 60 110 35 0.005 > log/dyn_-1_8192.txt 2>&1 &
             $PY dynres.py -1 4096 40 140 50 0.005 > log/dyn_-1_L140.txt 2>&1 &
             wait ;;
  rung)      # independent smooth-class solver (rung.py): beta_0 at a = -1, N = 2048 / 4096
             cd ../../PDE-N2/src && mkdir -p log rung
             $PY rung_run.py ladder 1 2048 12 60 > log/rl_1.txt 2>&1
             $PY rung_run.py ladder 1 4096 12 80 > log/rl4_1.txt 2>&1 ;;
  analysis)  $PY d2ana.py > d2/ana2.txt ;;
  *) echo "usage: cluster_runs.sh profiles|dynamics|rung|analysis"; exit 1 ;;
esac
