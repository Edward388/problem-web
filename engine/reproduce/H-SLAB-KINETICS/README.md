# H-SLAB-KINETICS: reproduce

**Status: refuted and withdrawn (2027-01-01).** The "if" side fails in n = 2: the increasing rate law W1 puts a thin convex
trapezoid above the slab at equal Aris modulus (+1.43%), by three independent codes. See counterexample/ (README.md, one script,
OUTPUT.txt). The material below is the first-case evidence as published on 2027-01-01; it stays as it was. Its shapes were not
thin, which is why it did not see the failure.

Head: fix n >= 2. For a rate law f on [0,1] (f(0) = 0, f > 0 on (0,1], f(1) = 1, continuous, locally Lipschitz on (0,1];
zero order admitted through its obstacle form), is the flat slab, at equal Aris length L = V/S, at least as effective as
every convex body in R^n at every Aris modulus Phi if and only if f is nondecreasing? Effectiveness eta = mean of f(u) over
the body, where Delta u = (Phi/L)^2 f(u) inside and u = 1 on the boundary (for non-monotone f: sup over steady states).

This folder holds the first case (n = 2): two independent codes, the judge of the rule committed before computing, the
stored data of all 768 points per code, and a subset that recomputes several cells from scratch.

## Requirements
Python 3 with numpy and scipy (codes A and B). The judge, summary and comparison scripts use the standard library only.

## Quick check (under a second, standard library only)

    python3 -I judge.py data/codeA_out 0.02 0.04 data/results_B.csv > verdicts.json
    python3 -I summarize.py verdicts.json

Expected: 42 YES (every nondecreasing law x every shape), 6 NO (the inhibited law LH10 x every shape); largest
shape-minus-slab value over the 672 nondecreasing-law points -3.4e-13 (code A) and 0 (code B, zero-order tie eta = 1).

## Recompute a subset (about 2.5 minutes in total, resumable pieces of at most about 20 s)

    python3 codeA/slabA.py slab rerunA/slab_A_P2.json P2          # also LH10, Z
    python3 codeA/slabA.py run disc P2 0.04 rerunA                # repeat each cell command until it prints DONE
    python3 codeA/slabA.py run disc P2 0.02 rerunA
    python3 codeA/slabA.py run disc LH10 0.04 rerunA
    python3 codeB/slab.py P2 0 8 ; python3 codeB/slab.py P2 8 16 ; python3 codeB/slab.py LH10 0 4 ; python3 codeB/slab.py LH10 4 8
    python3 codeB/mesh.py c disc ; python3 codeB/mesh.py f disc
    python3 codeB/fem.py disc P2 c up ; python3 codeB/fem.py disc P2 f up      # repeat until ALLDONE
    python3 -I compare.py

(create the folders rerunA/, codeB/out/ and codeB/meshes/ first.) Expected last line: REPRODUCED (168 values recomputed;
code A identical, code B equal to the stored 9-10 digit values). compare.py also prints the inhibited law LH10 on the disc
against the slab: disc above slab at Phi = 0.1-0.7 (by 0.54 at Phi = 0.7), below at Phi = 1.0. OUTPUT.txt is the output of
these commands.

Any other cell: `python3 codeA/slabA.py run SHAPE LAW H OUTDIR` with SHAPE in disc, square, tri, ell2, ell4, hex and
LAW in P2, P05, Z, MM1, MM10, MMm05, LH1, LH10; `python3 codeB/fem.py SHAPE LAW c|f up|down` with SHAPE in disc,
square, triangle, ellipse2, ellipse4, hexagon (meshes from codeB/mesh.py first), then `python3 codeB/merge.py`.

## Setting of the first case
- Shapes (all scaled to area/perimeter = 1, so phi = Phi): disc, square, equilateral triangle, ellipses of aspect 2 and 4,
  regular hexagon.
- Laws: P2 = u^2; P05 = u^0.5; Z = zero order; MM1 = 2u/(1+u); MM10 = 11u/(1+10u); MMm05 = 0.5u/(1-0.5u); LH1 = 4u/(1+u)^2
  (all nondecreasing); LH10 = 121u/(1+10u)^2 (f'(1) < 0, not monotone).
- Phi in {0.1, 0.2, 0.3, 0.5, 0.7, 1.0, 1.2, 1.4, 1.7, 2.0, 2.5, 3.0, 4.0, 5.0, 7.0, 10.0}.
- Code A: Cartesian finite differences, Shortley-Weller boundary, cut-cell weights, Newton continuation in Phi (primal-dual
  active set for zero order; up and down sweeps for LH10); slab by quadrature of the centre-value relation. Spacing
  h = 0.02 / 0.04 (0.01 / 0.02 for square, triangle, hexagon with P2 and MMm05).
- Code B (written by a separate agent from a written specification, without reading code A): P1 finite elements on
  body-fitted unstructured meshes (interior spacing 0.035 / 0.07, boundary 0.005 / 0.01), semismooth Newton; slab by
  shooting with all roots located.
- Judging rule (fixed before computing): per point and code, tol = max(2e-4, 2 |eta_fine - eta_coarse|); UNRESOLVED if
  2 |eta_fine - eta_coarse| > 0.02 eta_slab or not converged; EXCEEDS if eta_fine > eta_slab + tol. Cell YES = all 16 points
  not above the slab in both codes (for LH10 a YES would count as undecided); NO = some point EXCEEDS in both codes.

## What this does and does not show
Within n = 2, these 6 shapes and 16 moduli, no nondecreasing law puts a shape above the slab, in two codes; the inhibited law
LH10 puts every shape above the slab at small Phi. This is numerical evidence on a grid, not a proof. Not tested: n = 3, thin
shapes, laws that are non-monotone with f'(1) >= 0, moduli off the grid. Changes made during the computation (a convergence
threshold for code A, an extra mesh level for 6 cells chosen after their flags were seen, extra continuation steps for LH10 in
code B) are listed on the candidate page.
