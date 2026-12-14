#!/bin/bash
#SBATCH -J a6_attD4
#SBATCH -c 32
#SBATCH --mem=60G
#SBATCH -t 2:30:00
#SBATCH -o log_%j.out
# window 6 agent attack on AG-D4 / AG-D4+ (refutation search); scratch copy of klzg.c with long-double keys
cd "${SLURM_SUBMIT_DIR:-.}" || exit 1
tar xzf words.tar.gz
gcc -O3 -march=native -fopenmp -o klzga klzga.c -lm || exit 1
mkdir -p out
# failure side: full runs (all intervals up to the bound)
for spec in "F2313 1,2,3/2,1,13/3,13,1 18" "F2316 1,2,3/2,1,16/3,16,1 21" "F2513 1,2,5/2,1,13/5,13,1 18" "F3315 1,3,3/3,1,15/3,15,1 20" "F3414 1,3,4/3,1,14/4,14,1 19"; do
  set -- $spec; OMP_NUM_THREADS=32 timeout 150 ./klzga $1 $2 $3 1 60000 > out/full_$1.txt 2>&1
done
for g in F3315 F3414; do M=$(grep "^$g " fspec.txt | cut -d' ' -f2); timeout 180 python3 att.py $g $M words/$g.txt 32 > out/att_$g.txt 2>&1; done
# LC side: targeted ideals
while read n M L T; do timeout $T python3 att.py $n $M words/$n.txt 32 > out/att_$n.txt 2>&1; done < plan.txt
echo done
