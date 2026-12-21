#!/bin/bash
#SBATCH -J frob_ctl
#SBATCH --array=0-22
#SBATCH -c 1 --mem=4G -t 8:00:00
#SBATCH -o logs/frob_ctl_%A_%a.out
# Run from the folder that holds the files of src/ (B, default the current directory); PY is the Python with numpy.
B=${B:-$PWD}
PY=${PY:-python3}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd $B
mkdir -p out logs
# End != Z controls (107 RM classes from the LMFDB, 120 constructed E x E'): method A to 20000, method B check to 300.
i=$SLURM_ARRAY_TASK_ID
$PY frob_q.py control_curves.json 20000 300 $((i*10)) $((i*10+10)) > out/ctl_$i.txt
# Analyse: python3 frob_ctl_analyse.py out
