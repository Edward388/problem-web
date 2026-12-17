#!/bin/bash
#SBATCH -J a6_r4_NG2_zeit2
#SBATCH -p vcea
#SBATCH -N 1 -c 1 --mem=2G
#SBATCH -t 4:00:00
#SBATCH -o logs/zeit2_%A_%a.out
# N-FLUID-2a (2026-12-17 rerun, projection onto su(N) after every step): array task = N (3..8), seeds 1..6, horizon T
B=${B:-$PWD}
PY=${PY:-python3}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd $B
N=$SLURM_ARRAY_TASK_ID; T=${T:-8000}
out=out/zeit2_N${N}.txt
[ -f $out.done ] && exit 0
: > $out
for s in 1 2 3 4 5 6; do $PY zeitlin.py $N $T $s >> $out 2>> $out.err; done
touch $out.done; echo end $(date)
