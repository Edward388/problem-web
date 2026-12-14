#!/bin/bash
# Cluster runs behind PDE-N2, PDE-N1, PDE-D1 (numpy only; dense Newton with N x N Jacobians and dense eigenvalue
# problems: N = 4096-8192 needs 40-110 GB and hours of CPU). NOT laptop runs.
# Run from engine/reproduce/PDE-N2/src (the scripts write into ./out, ./bcont, ./hires, ./arcout next to themselves).
# Usage: bash ../jobs/cluster_runs.sh STEP        STEP in: kcurve | betacont | hires | attack
# Original jobs (2026-12-13/14): a6_pdek, a6_pdeb, a6_pdeh, a6_pdeh2, a6_attP1 (16-32 CPUs each).
set -e
PY=${PY:-python3}
mkdir -p log
case "$1" in
  kcurve)    # E1: beta_0(a) of the stable smooth profile, a = -1.5:0.05:1.0, N = 1024 (L = 80) and 2048 (L = 110)
             export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
             for a in $(seq -1.5 0.05 1.0); do echo "$a 1024 80 25"; echo "$a 2048 110 25"; done |
               xargs -P ${NPAR:-32} -L 1 bash -c "$PY kcurve.py \$0 \$1 \$2 \$3 > /dev/null 2> log/err_\$0_\$1.txt" ;;
  betacont)  # E2/E3: k_max(a) and the second crossing beta_1(a), a = -0.5, -1, -1.5, N = 6144 and 8192
             export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8
             $PY betacont.py -1.0 8192 30 40 1.25 0.005 > log/bc1.txt 2>&1 &
             $PY betacont.py -1.0 6144 30 40 1.25 0.005 > log/bc2.txt 2>&1 &
             $PY betacont.py -0.5 6144 30 40 0.70 0.005 > log/bc3.txt 2>&1 &
             $PY betacont.py -1.5 6144 30 40 1.80 0.005 > log/bc4.txt 2>&1 &
             wait ;;
  hires)     # E2: pseudo-arclength arcs in (beta, k): a = 0, -0.25, -0.5, -1 (bounded k) and a = 0.1, 0.2, 0.25 (monotone k)
             export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
             for a in 0.0 -0.5 -1.0 0.25 0.1 0.2 -0.25; do $PY hires.py arc $a 4096 60 > log/hires_arc_$a.txt 2>&1 & done
             $PY hires.py arc 0.1 3072 60 > log/hires_arc_0.1_3072.txt 2>&1 &
             wait ;;
  attack)    # refutation attempt: k-extrema, refined crossings and spectra (bc.py + specrun.py), a = -0.05 ... -1.5, 0.05, 0.5
             export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
             run() { $PY bc.py "$@" > log/bc_$1_$2.txt 2>&1 && $PY specrun.py $1 $2 $3 $4 > log/sp_$1_$2.txt 2>&1; }
             run -1.0 4096 30 40 1.45 0.005 &
             run -1.0 6144 30 40 1.45 0.005 &
             run -1.5 4096 30 40 1.85 0.005 &
             run -1.5 6144 30 40 1.85 0.005 &
             run -0.5 4096 30 40 0.95 0.005 &
             $PY bc.py -0.25 4096 25 30 0.55 0.004 > log/bc_m025.txt 2>&1 &
             $PY bc.py -0.25 6144 25 30 0.55 0.004 > log/bc_m025b.txt 2>&1 &
             $PY bc.py -0.1 4096 25 30 0.5 0.003 > log/bc_m01.txt 2>&1 &
             $PY bc.py -0.1 6144 25 30 0.5 0.003 > log/bc_m01b.txt 2>&1 &
             $PY bc.py -0.05 4096 25 30 0.5 0.002 > log/bc_m005.txt 2>&1 &
             ( $PY bc.py 0.5 4096 30 40 -1.5 0.005 > log/bc_p05.txt 2>&1; $PY bc.py 0.05 4096 25 30 0.3 0.003 > log/bc_p005.txt 2>&1 ) &
             wait ;;
  *) echo "usage: cluster_runs.sh kcurve|betacont|hires|attack"; exit 1 ;;
esac
echo "summary: $PY summarize.py bcont/*.jsonl hires/arc_*.jsonl out/bc_*.jsonl out/spec_*.jsonl"
