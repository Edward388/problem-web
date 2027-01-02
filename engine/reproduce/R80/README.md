# R80 reproduce: an explicit non-kite quadrilateral attracted to the square

r80_example.py (Python 3 standard library only, under a second):

    python3 -I engine/reproduce/R80/r80_example.py

Exact part (rational arithmetic, integer square roots; no floating point): builds a strictly convex cyclic
quadrilateral P whose vertices have rational coordinates and whose sides and diagonals have rational lengths, applies
the ear-incenter map once, and checks that P is strictly convex, that P is symmetric about neither diagonal (not a kite),
and that I(P) is exactly a square. Since the image of a square is a square, the whole orbit is attracted to the square.

Numerical part (floating point, sanity only): the kite half-angle formula cot a' = G(a, c) against the direct map on a
39 x 39 grid of kites, and convergence of the half-angles to pi/4 after 200 steps on the same grid.

Expected output: OUTPUT.txt.
