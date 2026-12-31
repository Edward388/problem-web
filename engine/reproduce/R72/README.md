# R72: degree-2 unit-disc covering below 2 pi/(2 + sqrt 3) (Bhattacharya-Mondal Problem 1.6)

Proof: engine/results/R72.md. This script is the exact certificate of part (i) (first proof) and checks (ii) and (iii).

## What the script checks (exact rational arithmetic, fractions.Fraction)
- Voronoi cell of each of the 6 centres among all lattice translates (box clipped by perpendicular-bisector half-planes of
  all centres within distance 4; completeness asserted); max squared vertex distance <= 1 means the unit discs cover R^2.
- The 6 cell areas sum exactly to |det U| (every cell found, none overlapping).
- Degree: number of other centres within distance rho = 1 (must be >= 2 for every centre).
- Density 6 pi/|det U| < 2 pi/(2 + sqrt 3), decided exactly via (2D - 12) > 0 and (2D - 12)^2 > 108.
The enumeration range of lattice translates uses a floating-point smallest singular value, asserted with a margin; no
covering, degree, area or density decision uses floating point.

## Run

    python3 -I b_verify.py cert 1 '[["2564985178803/1000000000000","25589/100000000000"],["0","548932807831/125000000000"]]' '[["0","0"],["718302269137/1000000000000","339146242439/200000000000"],["216506405941/250000000000","243216400153/62500000000"],["2564985364603/1000000000000","105983201989/31250000000"],["158432763701/100000000000","239146230399/200000000000"],["15843277071/10000000000","439146230199/200000000000"]]'

Expected output (2026-12-31):

    given: k=6 |det|=11.264036129962 maxR2=0.999999998001 cover=True degs=[2, 2, 2, 2, 2, 2] deg>=2=True cell-areas-sum==|det|:True min centre dist=1.000000 density=1.673428219 s(rho)=1.683574429 beats=True EXACT(density < s(rho))=True EXACT(k pi/|det| < 2pi/(2+sqrt3))=True |det|=1408004516245230373606293/125000000000000000000000
    ALL PASS

The columns of U are the period vectors u, v. Python 3 standard library only; about 0.1 s.
