#!/bin/bash
#SBATCH -J frob_m1
#SBATCH --array=0-30
#SBATCH -c 1 --mem=4G -t 6:00:00
#SBATCH -o logs/frob_m1_%A_%a.out
# Run from the folder that holds the files of src/ (B, default the current directory); PY is the Python with numpy.
B=${B:-$PWD}
PY=${PY:-python3}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd $B
mkdir -p out logs
# End = Z sample (300 LMFDB curves, 242 isogeny classes): tasks 0-29 = method A (Hasse-Witt) to p = 20000, ten curves each;
# task 30 = method B (point counts over F_p and F_{p^2}) to p = 1500 for curves 0-59.
i=$SLURM_ARRAY_TASK_ID
if [ $i -lt 30 ]; then $PY m1_ss.py m1_curves.json A 20000 $((i*10)) $((i*10+10)) > out/m1_$i.out
else $PY m1_ss.py m1_curves.json B 1500 0 60 > out/m1_$i.out; fi
# Analyse: python3 m1_analyse.py out
