# LE-38 reproduce

Literature error LE-38: Burghardt and Kubaczka, Chem. Eng. Process. 35 (1996) 65-74, DOI 10.1016/0255-2701(95)04115-X. The abstract's claim that the shape parameter h lies in the range 0-2 for all simply connected pellets is false under the paper's own definition of the characteristic dimension R. The effectiveness-factor formula (Eqs. (34)-(35)) and the 6% comparisons for cylinders, hollow cylinders and parallelepipeds are not affected.

Run: `python3 le38_check.py` (Python 3 with numpy, about two seconds).

Definitions (paper, p. 68): h = R F/V - 1 (Eq. (31)), F the external surface and V the volume of the pellet. R: of three mutually perpendicular pellet dimensions the smallest is selected, and R is half of the largest width of the pellet along that direction.

Lemma A (used for "every reading of R"): for a convex body K, the longest chord parallel to a direction u is the radial function of the difference body K - K, whose support function is the width of K. So every longest chord is at least the minimal width w_min, and R >= w_min/2 for every choice of the three perpendicular directions. As h increases with R, h >= (w_min/2) F/V - 1.

What is checked:
- sanity: the formula gives h = 2 for the sphere and the cube, h = 1 for the infinite cylinder, h = 0 for the infinite slab (the paper's values);
- regular tetrahedron, edge 1: V = 1/(6 sqrt 2), F = sqrt 3, minimal width 1/sqrt 2 (exact, over facet-vertex and edge-edge pairs; also sampled over 200000 directions), attained by the segment joining the midpoints of two opposite edges. Hence h >= 3 sqrt 3 - 1 = 4.196 for every reading of R, with equality when the frame contains that segment;
- circular cone, base radius 1, height H: with the axis as one of the three directions, R = min(H, 2)/2 and h = 1/2 + (3/2) sqrt(1 + H^2) for H <= 2 (2.621 at H = 1, 2.030 at H = 0.2), h = 3(1 + sqrt(1 + H^2))/H - 1 for H >= 2; both exceed 2 for every H > 0. For H <= 1 the minimal width is H, so h > 2 under every reading of R.

Only the range statement for h is refuted. The paper itself states it as an assumption in the body (p. 67, "may feel justified in assuming") and conditionally in the Conclusions (p. 73, "if ... R ... is reasonably selected"); the abstract (p. 65) states it without condition.

Expected output (also in OUTPUT.txt):
```
PASS sphere: R = radius, h = 2 (paper: h = 2)
PASS cube (edge 1): R = 1/2, h = 2
PASS infinite cylinder: R = radius, h = 1 (paper: h = 1)
PASS infinite slab: R = half-thickness, h = 0 (paper: h = 0)
PASS tetrahedron vertices: all six edges have length 1
PASS V = 1/(6 sqrt 2) = 0.117851, F = sqrt 3 = 1.732051
PASS exact minimal width (facet-vertex and edge-edge pairs) = 0.707107 = 1/sqrt 2
PASS sampled minimal width over 200000 directions = 0.708491 >= 1/sqrt 2
PASS the segment joining midpoints of opposite edges lies in K, has length 1/sqrt 2 = width along it: R = 1/(2 sqrt 2) is attained
PASS tetrahedron: h >= 3 sqrt 3 - 1 = 4.196152 > 2 for every choice of R allowed by the rule (Lemma A)
PASS tetrahedron: 3V/F = inradius = 0.204124 < R_min = 0.353553 (h <= 2 would need R <= 3V/F)
     H      h (axis in frame)   minimal width   h lower bound (any frame, Lemma A)
PASS cone H = 0.05: sampled minimal width 0.056324 >= exact formula 0.050000
    0.05   2.001874            0.050000        2.001874
PASS cone H = 0.05: h = 2.001874 > 2 with the axis as one of the three directions
PASS cone H = 0.05 <= 1: minimal width = H, so h > 2 under every reading of R
PASS cone H = 0.2: sampled minimal width 0.206321 >= exact formula 0.200000
    0.20   2.029706            0.200000        2.029706
PASS cone H = 0.2: h = 2.029706 > 2 with the axis as one of the three directions
PASS cone H = 0.2 <= 1: minimal width = H, so h > 2 under every reading of R
PASS cone H = 0.5: sampled minimal width 0.506315 >= exact formula 0.500000
    0.50   2.177051            0.500000        2.177051
PASS cone H = 0.5: h = 2.177051 > 2 with the axis as one of the three directions
PASS cone H = 0.5 <= 1: minimal width = H, so h > 2 under every reading of R
PASS cone H = 1: sampled minimal width 1.006305 >= exact formula 1.000000
    1.00   2.621320            1.000000        2.621320
PASS cone H = 1: h = 2.621320 > 2 with the axis as one of the three directions
PASS cone H = 1 <= 1: minimal width = H, so h > 2 under every reading of R
PASS cone H = 1.5: sampled minimal width 1.506295 >= exact formula 1.500000
    1.50   3.204163            1.500000        3.204163
PASS cone H = 1.5: h = 3.204163 > 2 with the axis as one of the three directions
PASS cone H = 2: sampled minimal width 1.788863 >= exact formula 1.788858
    2.00   3.854102            1.788858        3.341648
PASS cone H = 2: h = 3.854102 > 2 with the axis as one of the three directions
PASS cone H = 5: sampled minimal width 1.961167 >= exact formula 1.961162
    5.00   2.659412            1.961162        2.588349
PASS cone H = 5: h = 2.659412 > 2 with the axis as one of the three directions
PASS cone H = 20: sampled minimal width 1.997507 >= exact formula 1.997505
   20.00   2.153748            1.997505        2.149814
PASS cone H = 20: h = 2.153748 > 2 with the axis as one of the three directions
PASS cone H = 1: h = 1/2 + (3/2) sqrt 2 = 2.621320
PASS closed form h = 1/2 + (3/2) sqrt(1 + H^2) > 2 on (0, 2]; -> 2 as H -> 0
PASS closed form h = 3 (1 + sqrt(1 + H^2))/H - 1 > 2 for H >= 2; -> 2 as H -> infinity
ALL PASS
```
