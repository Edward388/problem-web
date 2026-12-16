#!/bin/bash
#SBATCH -J wkl1x
#SBATCH -c 1
#SBATCH --mem=6G
#SBATCH -t 6:00:00
#SBATCH -o logs/wkl1x_%A_%a.out
# WKL-1 holding side: one (group, length, shard) per array element, from tasks_ext.txt.
# Usage (from this folder): mkdir -p logs; sbatch --array=0-77 run_WKL1x.sbatch
# Run with the src/ folder next to this one; outputs go to ../src/out/.
cd ../src; mkdir -p out
PY=${PY:-python3}
L=$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" ../jobs/tasks_ext.txt); o=$(echo $L | awk '{print $8}')
grep -q "^LEN" $o 2>/dev/null && ! grep -q PARTIAL $o && { echo "done already"; exit 0; }
rm -f $o; timeout 5.7h $PY $L
