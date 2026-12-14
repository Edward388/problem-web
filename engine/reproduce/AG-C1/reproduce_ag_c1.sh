#!/bin/sh
# reproduce_ag_c1.sh: laptop-sized reproduction for AG-C1 (finite Weyl groups), a few seconds.
#   1. klz.c on every Bruhat interval of S5 (A4), S6 (A5), B4, D4, F4: Z log-concavity, KL/R identity check.
#   2. Cross-check of two independent codes: gzint.c (Dyer's path formula inside one interval) against klz.c
#      (recursion on the whole group) on every interval of S5 and S6: the multisets of (length, Z, rank sizes) must agree.
# The full runs (S7, S8 = 170,288,585 intervals, B5, D5, D6, samples of E6 and B6, Gaetz's S14 interval) are cluster
# runs: see README.md.
set -e
cd "$(dirname "$0")"
CC=${CC:-cc}
mkdir -p build
$CC -O2 -o build/klz src/klz.c -lm
$CC -O2 -DD=32 -o build/gzint src/gzint.c
sed 's/%200000==0/%1==0/' src/klz.c > build/klzdump.c && $CC -O2 -o build/klzdump build/klzdump.c -lm
echo "=== 1. klz.c, all intervals (Z = IC open-piece polynomial) ==="
for t in A4 A5 B4 D4 F4; do
  echo "\$ klz $t 1 1 1"
  build/klz $t 1 1 1 | grep -E "identity check|intervals tested|Z\(IC open\)"
done
echo
echo "=== 2. gzint.c against klz.c, every interval of S5 and S6 ==="
for t in 5 6; do
  build/gzint all $t 2>/dev/null | sort > build/g$t.s
  build/klzdump A$((t-1)) 1 0 1 build/dump$t.txt > /dev/null
  awk '{L=$3; s=L" Z"; for(i=5;i<=5+L;i++) s=s" "$i; s=s" rk"; for(i=5+2*(L+1)+2;i<=5+3*(L+1)+1;i++) s=s" "$i; print s}' build/dump$t.txt | sort > build/k$t.s
  echo "S$t: gzint $(wc -l < build/g$t.s | tr -d ' ') intervals, klz $(wc -l < build/k$t.s | tr -d ' ') intervals, lines that differ: $(diff build/k$t.s build/g$t.s | wc -l | tr -d ' ')"
done
