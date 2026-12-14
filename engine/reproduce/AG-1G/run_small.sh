#!/bin/sh
# run_small.sh (AG-1G): laptop-sized check, about 2 s. Labels in {2,3,4,inf}, rank 4-5, small length bounds.
# Uses klzg.c from ../AG-D4/src. Each run prints the KL/R identity check, the number of intervals and MINFAIL
# ("none" = no interval with non-log-concave Z up to the length bound). The large runs are cluster runs: see README.md.
set -e
cd "$(dirname "$0")"
mkdir -p build
${CC:-cc} -O2 -o build/klzg ../AG-D4/src/klzg.c -lm
for spec in \
  "B4t(affine_B4) 1,2,3,2,2/2,1,3,2,2/3,3,1,3,2/2,2,3,1,4/2,2,2,4,1 12" \
  "C4_3334(hyperbolic_4-cycle) 1,3,2,4/3,1,3,2/2,3,1,3/4,2,3,1 12" \
  "P344(hyperbolic_path_[3,4,4]) 1,3,2,2/3,1,4,2/2,4,1,4/2,2,4,1 13"; do
  set -- $spec
  echo "\$ klzg $1 $2 $3"
  build/klzg "$1" "$2" "$3" | grep -E "^group|identity check|intervals tested|MINFAIL"
  echo
done
