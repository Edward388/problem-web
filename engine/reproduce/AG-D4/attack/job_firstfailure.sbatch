#!/bin/bash
#SBATCH -J a6_attD4b
#SBATCH -c 32
#SBATCH --mem=60G
#SBATCH -t 0:50:00
#SBATCH -o log2_%j.out
cd "${SLURM_SUBMIT_DIR:-.}" || exit 1
test -d w2 || tar xzf words.tar.gz
gcc -O3 -march=native -fopenmp -o klzga klzga.c -lm || exit 1
mkdir -p out2
for spec in "G3313 1,3,3/3,1,13/3,13,1 17" "G3413 1,3,4/3,1,13/4,13,1 17" "G3314 1,3,3/3,1,14/3,14,1 18"; do
  set -- $spec; OMP_NUM_THREADS=32 timeout 240 ./klzga $1 $2 $3 1 90000 > out2/full_$1.txt 2>&1
done
while read n M; do timeout 150 python3 att.py $n $M w2/$n.txt 32 > out2/att_$n.txt 2>&1; done < fspec2.txt
echo done
