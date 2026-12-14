#!/bin/bash
# Cluster runs behind the AG-D4 / AG-D4+ / AG-1G / AG-D2 evidence (Slurm; adjust -c, --mem, -t to your cluster).
# These are NOT laptop runs: the rank-3 sweep used 32 + 16 CPUs and up to 150 GB for about a day.
# Run from engine/reproduce/AG-D4 after:  mkdir -p build out && gcc -O3 -march=native -fopenmp -o build/klzg src/klzg.c -lm
#
# 1. All 365 triangles with labels in {2..12, inf}: all intervals up to the length reached with an element cap of 40,000
#    (the incomplete last length level is dropped).  Output: one file per triangle in out/R3ALL/.
#      sbatch -c 32 --mem=150G -t 24:00:00 --wrap 'bash jobs/cluster_runs.sh R3ALL'
# 2. Summary and table:  sh src/summ3.sh R3ALL out > results/fullruns_summary.txt ;  python3 src/d4final.py
# 3. Targeted dihedral-insertion search (lower ideals, env IDEAL):  bash jobs/cluster_runs.sh D4INS 'a_b_c ...'
# 4. Rank 4-5 (AG-D2 test groups, AG-1G reverse test groups):  bash jobs/cluster_runs.sh D2 ; bash jobs/cluster_runs.sh REV
# 5. Extra triangles (2,3,20), (3,3,10), ... :  bash jobs/cluster_runs.sh R3B
set -e
K=${KLZG:-build/klzg}
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}
case "$1" in
  R3ALL) mkdir -p out/R3ALL
         for s in 0 1 2 3 4 5; do python3 src/gen_mats.py R3ALL $s 6; done > out/R3ALL/list.txt
         xargs -P ${NPAR:-16} -L 1 sh -c "$K \$0 \$1 200 1 40000 > out/R3ALL/\$0.txt 2>&1" < out/R3ALL/list.txt ;;
  R3B)   mkdir -p out/R3B; python3 src/gen_mats.py R3B > out/R3B/list.txt
         xargs -P ${NPAR:-8} -L 1 sh -c "$K \$0 \$1 200 1 80000 > out/R3B/\$0.txt 2>&1" < out/R3B/list.txt ;;
  D2)    mkdir -p out/D2; ( python3 src/gen_mats.py R3; python3 src/gen_mats.py D2 ) > out/D2/list.txt
         xargs -P ${NPAR:-8} -L 1 sh -c "$K \$0 \$1 200 1 100000 > out/D2/\$0.txt 2>&1" < out/D2/list.txt ;;
  REV)   mkdir -p out/REV; python3 src/gen_mats.py REV > out/REV/list.txt
         xargs -P ${NPAR:-8} -L 1 sh -c "$K \$0 \$1 200 1 60000 > out/REV/\$0.txt 2>&1" < out/REV/list.txt ;;
  D4INS) mkdir -p out/D4INS; KLZG=$PWD/$K python3 src/d4ins.py ${NPAR:-32} x $2 > out/D4INS/result.txt ;;
  *) echo "usage: cluster_runs.sh R3ALL|R3B|D2|REV|D4INS ['a_b_c ...']"; exit 1 ;;
esac