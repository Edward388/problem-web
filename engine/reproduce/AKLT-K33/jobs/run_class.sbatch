#!/bin/bash
#SBATCH -J aklt_class
#SBATCH -c 16
#SBATCH --mem=64G
#SBATCH -t 6:00:00
# One class of connected graphs: max degree D on n vertices (extra geng flags, e.g. -d3 for cubic).
# usage: GENG=/path/to/nauty/geng PY=python3 sbatch run_class.sbatch D n [geng-flags]
cd "$(dirname "$0")/../src"
${PY:-python3} run_aklt.py "$GENG" "$1" "$2" ../results/out 16 200 "${3:--}"
${PY:-python3} summarise.py ../results/out > ../results/summary_new.txt
