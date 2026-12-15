#!/bin/bash
#SBATCH -J nrw1p_W1H
#SBATCH -c 32
#SBATCH --mem=24G
#SBATCH -t 3:00:00
# NR-W1' evidence (run from this folder: sbatch jobs/run_W1H.sbatch).
# (1) smallest failing index in Larson's family U_{m,k}* with parallel classes, exhaustive over sorted class vectors
#     (k=4: sum<=80, k=5: sum<=85, k=6: sum<=78), all m;
# (2) random + hill-climb over cothickenings of all matroids on <= 7 elements;
# (3) W_i of all simple matroids on <= 9 elements from the matroid_database package (pip install matroid_database),
#     whose unpacked files allr<r>n0<n>.txt.xz are expected in $MDB (set it before submitting).
set -e
cd "$(dirname "$0")/../src/NR-W1"
mkdir -p out
PY=${PY:-python3}
: "${MDB:?set MDB to the folder with allr<r>n0<n>.txt.xz}"
gcc -O2 -o wcheck wcheck.c
{
for w in 0 1 2 3; do echo "larson 4 80 $w 4 out/larson_k4_$w.txt"; done
for w in $(seq 0 9); do echo "larson 5 85 $w 10 out/larson_k5_$w.txt"; done
for w in $(seq 0 11); do echo "larson 6 78 $w 12 out/larson_k6_$w.txt"; done
for w in 0 1 2 3 4; do echo "base 7 2400 $w 5 $MDB out/base_$w.txt"; done
} > tasks.txt
( for n in 3 4 5 6 7 8 9; do for r in 1 2 3 4; do f=$MDB/allr${r}n0$n.txt.xz; [ -f $f ] || continue
    o=out/db_n${n}r${r}.txt; [ -s $o ] || xz -dc $f | ./wcheck $n $r 0 > $o
    dr=$((n-r)); if [ $dr -gt $r ]; then o=out/db_n${n}r${dr}d.txt; [ -s $o ] || xz -dc $f | ./wcheck $n $r 1 > $o; fi
  done; done ) &
cat tasks.txt | xargs -P 31 -L 1 bash -c 'o=${@: -1}; [ -s $o ] && exit 0; timeout 2.8h '$PY' wcoth.py "$@"' _
wait
grep -h "^SUM" out/*.txt > out/SUMMARY.txt
