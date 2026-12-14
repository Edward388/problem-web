#!/bin/sh
# run_small.sh (AG-D2): laptop-sized check, about 2 s.
#   - D2 test groups (a label 5 or 6, every rank-3 standard parabolic log-concave): no failure expected.
#   - H4 (contains the failing parabolic H3): fails, with the same interval as H3 (u, v inside the H3 parabolic).
# Uses klzg.c from ../AG-D4/src. The large runs are cluster runs: see README.md.
set -e
cd "$(dirname "$0")"
mkdir -p build
${CC:-cc} -O2 -o build/klzg ../AG-D4/src/klzg.c -lm
for spec in \
  "K4_5(K4_all_3,m12=5) 1,5,3,3/5,1,3,3/3,3,1,3/3,3,3,1 9" \
  "P454(path_[4,5,4]) 1,4,2,2/4,1,5,2/2,5,1,4/2,2,4,1 12" \
  "H4 1,5,2,2/5,1,3,2/2,3,1,3/2,2,3,1 13"; do
  set -- $spec
  echo "\$ klzg $1 $2 $3"
  build/klzg "$1" "$2" "$3" | grep -E "^group|identity check|intervals tested|MINFAIL"
  echo
done
