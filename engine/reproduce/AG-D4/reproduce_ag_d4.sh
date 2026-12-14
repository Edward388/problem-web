#!/bin/sh
# reproduce_ag_d4.sh: small, laptop-sized reproduction of the AG-D4 evidence (a few seconds in total).
#   (a) H3 = W(2,3,5): every interval of the finite group (120 elements, l(v) <= 13 also shown); first non-log-concave Z.
#   (b) the Kazhdan-Lusztig / R-polynomial identity check  sum_y R_{x,y} P_{y,w} = q^{l(w)-l(x)} P_{x,w}(1/q)
#       on 3000 random pairs, printed by every klzg run (a run with "bad > 0" is discarded).
#   (c) rule check on a few triangles on both sides of the rule, at small length bounds, plus one witness of the
#       corrected first-failure length (m+4 for m >= 13, no label 2).
#   (d) exact checker (integers only, no floating point, independent of klzg.c) on F1(7) in W(2,3,7), F1(6) in the
#       affine group W(2,3,6), and the H3 witness.
# Usage: sh reproduce_ag_d4.sh            (needs a C compiler and python3; no third-party packages)
# The large runs (365 triangles, rank 4-5, targeted ideals) are cluster runs: see README.md.
set -e
cd "$(dirname "$0")"
CC=${CC:-cc}
mkdir -p build
$CC -O2 -o build/klzg src/klzg.c -lm 2>/dev/null || $CC -O2 -o build/klzg src/klzg.c -lm
K=build/klzg
RULE="python3 src/rule.py"
run() {  # run NAME MATRIX BOUND a b c
  echo "\$ klzg $1 $2 $3"
  $K "$1" "$2" "$3" > build/run_$1.txt
  $RULE report "$4" "$5" "$6" < build/run_$1.txt
  echo
}
echo "=== (a) H3 = W(2,3,5) counterexample (matrix: m12=2, m13=3, m23=5) ==="
run H3all 1,2,3/2,1,5/3,5,1 200 2 3 5
run H3_l13 1,2,3/2,1,5/3,5,1 13 2 3 5
echo "=== (b) KL/R identity check, per run (copied from the klzg output above and below) ==="
grep -H "identity check" build/run_H3all.txt build/run_H3_l13.txt
echo
echo "=== (c) rule check: triangles on both sides of the rule (small length bounds) ==="
run T237 1,2,3/2,1,7/3,7,1 12 2 3 7
run T245 1,2,4/2,1,5/4,5,1 16 2 4 5
run T337 1,3,3/3,1,7/3,7,1 15 3 3 7
run T366 1,3,6/3,1,6/6,6,1 13 3 6 6
run T236_affineG2 1,2,3/2,1,6/3,6,1 11 2 3 6
run T255 1,2,5/2,1,5/5,5,1 16 2 5 5
echo "--- corrected first-failure length, no label 2 and m >= 13: (3,3,13) fails at l(v) = m+4 = 17 (lower ideal [e,v] only) ---"
echo "\$ IDEAL=2,3,2,3,2,3,1,2,3,2,3,2,3,2,3,2,3 klzg T3313 1,3,3/3,1,13/3,13,1 60"
IDEAL=2,3,2,3,2,3,1,2,3,2,3,2,3,2,3,2,3 $K T3313 1,3,3/3,1,13/3,13,1 60 > build/run_T3313_ideal.txt
$RULE report 3 3 13 < build/run_T3313_ideal.txt
echo
echo "=== (d) exact checker (integers only; independent of klzg.c) ==="
python3 src/exact_check.py F1 7 3
python3 src/exact_check.py F1 6 3
python3 src/exact_check.py H3
