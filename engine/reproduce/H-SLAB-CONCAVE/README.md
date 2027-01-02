# H-SLAB-CONCAVE: reproduce

Head (fixed n >= 2): a rate law f on [0,1] (continuous, nondecreasing, C^1 on (0,1], f(0) = 0, f > 0 on (0,1], f(1) = 1) is
slab-dominant (eta_Omega(Phi; f) <= eta_slab(Phi; f) for every convex body Omega in R^n and every Aris modulus Phi, comparing at
equal Aris length L = V/S) if and only if the slab flux Q_f(x) is concave in the half-thickness x. Here Delta u = (Phi/L)^2 f(u)
in Omega, u = 1 on the boundary, eta = mean of f(u) over Omega; Q_f(x) = U'(x) for U'' = f(U) on (-x, x), U(+-x) = 1, and
eta_slab(Phi; f) = Q_f(Phi)/Phi. The "only if" half is Result R77 (engine/results/R77.md); the open half is
"Q_f concave => slab-dominant".

This folder holds the first case (n = 2) of the open half: 6 laws with concave Q_f x 9 convex bodies x 10 moduli, two
independent codes, the judging rule committed before computing, all stored points, and the rerun of the 5 cells that the
first run left undecided.

## Quick check (standard library only, under a second)

    python3 -I undecided/judge2.py undecided/rerun_out

It applies the committed rule to first/out/points.jsonl with the 14 rerun points (undecided/rerun_out/*.out) replacing the
first-run values at the same (law, body, code, Phi). Expected last lines (see OUTPUT.txt):

    YES total = 54
    NO total = 0
    UNDECIDED total = 0

The first run alone (before the rerun) is judged by `python3 -I first/judge.py` (first/OUTPUT_first_run.txt: 49 YES, 0 NO,
5 UNDECIDED; per-cell table with the largest value of D and the code agreement).

## Judging rule (committed before any 2-D computation)
D = (eta_body - eta_slab)/eta_slab at the finer level; e = |D_fine - D_coarse|; tol = 1e-4. A point is BELOW in a code if
D + e <= tol, ABOVE if D - e > tol, otherwise UNRESOLVED (a failed solve counts as UNRESOLVED, never as yes or no). A cell
(law, body) is YES if every Phi point is BELOW in both codes, NO if some point is ABOVE in both codes, otherwise UNDECIDED.

## Laws, bodies, moduli
- Laws (first/laws.py): W_0.006 and W_0.005 (a Michaelis-Menten law mixed with a small steep Hill switch, normalised; Q_f
  concave but nearly affine near x = 0.61), u^0.2 (dead core; Lipschitz regularisation with delta -> 1e-9), u^2,
  11u/(1+10u), 0.1u/(1-0.9u).
- Bodies (first/bodies.py): equilateral triangle; circular sectors of 60, 90, 120 degrees; disc; square; hybrids H_d =
  convex hull of the unit disc and the point (d, 0), d = 3, 6, 12.
- Moduli: Phi in {0.2, 0.4, 0.55, 0.6, 0.65, 0.8, 1.0, 1.5, 2.5, 5}.

## Codes (Python 3 with numpy and scipy)
- Code A, first/femA.py: P1 finite elements on a Delaunay mesh, lumped reaction, damped Newton.
- Code B, first/fdB.py: Cartesian finite differences with Shortley-Weller boundary treatment, damped Newton.
- Slab values, first/slab1d.py: quadrature in the centre value (cross-checked against shooting to 5e-11).
- Levels h = L/(k max(1, min(Phi, 2.5))), k = 10 and 20. Validation (first/validate.py): f = u on the disc against the exact
  Bessel formula, second order, errors about 1e-5 to 3e-5.
- Driver first/run_cell.py (one law, one body, one code; appends to first/out/points.jsonl and skips points already there).
  To recompute a cell from scratch, work in a copy of this folder, delete first/out/points.jsonl (keep the slab_*.json files)
  and run, for example, `python3 first/run_cell.py u^2 disc A` (seconds to minutes per cell, depending on the body and law).
- Rerun of the 5 undecided cells, undecided/rerun.py (same meshes and codes, continuation in Phi with an adaptive step):
  `python3 undecided/rerun.py W0.006 hybrid6 A 1.5` prints one JSON line. The u^0.2 points on H_6 and H_12 at Phi = 2.5 and
  5 take several minutes each; they were run on a computing cluster.
- Copies: the scripts are copied unchanged from the engine's working repository, except the first docstring line of
  undecided/rerun.py and its import path (the folder layout differs).

## Results
54 of 54 cells YES, 0 NO, 0 UNDECIDED. No point is ABOVE in either code. Smallest margin D = -1.43e-4 (W_0.005, disc,
Phi = 0.2; e = 2.8e-7); at Phi >= 0.4 every margin is <= -1.35e-3. Code agreement max |D_A - D_B| from 6e-5 (Phi = 0.2) to
7.7e-3 (Phi = 5). Two secondary predictions failed: the body nearest the slab is the disc at every Phi for every law (the
prediction named the thin hybrids), and for the W laws the smallest margin is at the grid end Phi = 0.2 (not near 0.6).

Checked range of the holding side: n = 2; the 6 laws x 9 bodies x 10 moduli above. Not tested: thin bodies in the Jensen
region for concave laws; n = 3 bodies other than the axisymmetric ones of the earlier head (H-SLAB-KINETICS folder); Phi
outside [0.2, 5] on this grid.
