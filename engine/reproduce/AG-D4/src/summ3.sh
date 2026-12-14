#!/bin/bash
# one line per rank-3 run: name | bound | elements | tested | Z failures | MINFAIL
# usage: summ3.sh [SUBDIR=R3ALL] [OUTDIR=out]   (OUTDIR holds the klzg output files, one per triangle)
cd "${2:-out}" || exit 1
for f in ${1:-R3ALL}/R_*.txt */T*.txt; do [ -f $f ] || continue
 b=$(grep -o "BOUND [0-9]* elements [0-9]*" $f); t=$(grep -o "intervals tested [0-9]*" $f | grep -o "[0-9]*"); z=$(grep "Z(IC open)" $f | grep -o "failures [0-9]*" | grep -o "[0-9]*"); m=$(grep "MINFAIL" $f | sed 's/  MINFAIL //')
 echo "$f|$b|$t|$z|$m"; done
