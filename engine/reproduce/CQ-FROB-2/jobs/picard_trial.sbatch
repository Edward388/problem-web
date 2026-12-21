#!/bin/bash
#SBATCH -J frob_pictrial
#SBATCH -c 1 --mem=2G -t 0:10:00
#SBATCH -o logs/frob_pictrial_%A_%a.out
# Run from the folder that holds the files of src/ (B, default the current directory); PY is the Python with numpy.
B=${B:-$PWD}
PY=${PY:-python3}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd $B
mkdir -p out logs
# Validations of the Hasse-Witt code for Picard curves (trace against point counts over F_p and F_{p^2}) and one small run.
set -euo pipefail
$PY picard_ss.py validate 5,7,11,13,17,19,23,29,31 > out/pic_trial.txt
$PY picard_val2.py >> out/pic_trial.txt
$PY picard_ss.py run 401 300 5 >> out/pic_trial.txt
grep -q "mismatches(N=1-tr)=0 " out/pic_trial.txt && grep -q "VALIDATE2 .* mismatches=0 " out/pic_trial.txt && grep -q "^RES p=401" out/pic_trial.txt
echo "PIC TRIAL OK"
