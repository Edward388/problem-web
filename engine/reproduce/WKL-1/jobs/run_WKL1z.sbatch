#!/bin/bash
#SBATCH -J a6_r4_WKL1z
#SBATCH -p vcea
#SBATCH -c 1
#SBATCH --mem=6G
#SBATCH -t 6:00:00
#SBATCH -o /home/yoonsu.lee/a6eng_py/logs/r4_WKL1z_%A_%a.out
# WKL-1 hardening (2026-12-17): (7,7,7) and (8,8,8) at length 19, 24 shards each (tasks_L19.txt).
# one (group, length, shard) per array element (tasks_L19.txt); schub.py LMIN SHARD NSH options.
cd ~/a6eng_py/r3/WKL; mkdir -p out
PY=~/a6eng_py/venv_knots/bin/python
L=$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" tasks_L19.txt); o=$(echo $L | awk '{print $8}')
grep -q "^LEN" $o 2>/dev/null && ! grep -q PARTIAL $o && { echo "done already"; exit 0; }
rm -f $o; timeout 5.7h $PY $L
