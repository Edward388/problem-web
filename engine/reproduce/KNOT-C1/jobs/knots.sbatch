#!/bin/bash
#SBATCH -J knots_c1c2
#SBATCH -c 16
#SBATCH --mem=32G
#SBATCH -t 12:00:00
#SBATCH -o knots_%j.out
# KNOT-C1 / KNOT-C2 evidence: every knot of KnotInfo (database_knotinfo) through SnapPy, resumable (120 s cap per knot).
# Requires a Python environment with snappy and database_knotinfo (see ../README.md). Run from engine/reproduce/KNOT-C1.
cd "${SLURM_SUBMIT_DIR:-.}" || exit 1
mkdir -p results
python src/knots_inc.py 16 results/knots_c1c2.jsonl
python src/analyze_knots.py results/knots_c1c2.jsonl > results/analysis.txt
