#!/bin/bash
#SBATCH -J frob_ctltrial
#SBATCH -c 1 --mem=2G -t 0:20:00
#SBATCH -o logs/frob_ctltrial_%A_%a.out
# Run from the folder that holds the files of src/ (B, default the current directory); PY is the Python with numpy.
B=${B:-$PWD}
PY=${PY:-python3}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd $B
mkdir -p out logs
# Trial and validation before the control array: genus-2 p-rank 0 iff both elliptic factors supersingular (E x E', p <= 2000).
set -euo pipefail
$PY frob_q.py control_curves.json 300 300 0 2 > out/ctl_trial_q.txt
grep -q "ALL DONE" out/ctl_trial_q.txt && ! grep -q MISMATCH out/ctl_trial_q.txt
$PY ctl_check.py control_curves.json 2000 > out/ctl_check.txt
grep -q "CHECK DONE" out/ctl_check.txt && ! grep -q "^ECHECK" out/ctl_check.txt
echo "CTL TRIAL OK"
