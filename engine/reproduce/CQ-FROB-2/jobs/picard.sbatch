#!/bin/bash
#SBATCH -J frob_pic
#SBATCH -c 16 --mem=8G -t 1:30:00
#SBATCH -o logs/frob_pic_%A_%a.out
# Run from the folder that holds the files of src/ (B, default the current directory); PY is the Python with numpy.
B=${B:-$PWD}
PY=${PY:-python3}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd $B
mkdir -p out logs
# p-rank-0 fraction of 20000 random smooth Picard curves y^3 = x^4 + a x^2 + b x + c over F_p, 108 primes 5..601 (picard_tasks.txt).
set -euo pipefail
mkdir -p out/picard
xargs -P 16 -L 1 sh -c '$0 picard_ss.py run "$1" "$2" "$3" > out/picard/p_$1.txt' $PY < picard_tasks.txt
n=$(cat out/picard/p_*.txt | grep -c "^RES")
[ "$n" -eq "$(wc -l < picard_tasks.txt)" ] && echo "ALL DONE" > out/picard/ALL_DONE
# Analyse: python3 picard_analyse.py out/picard
