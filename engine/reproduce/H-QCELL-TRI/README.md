# H-QCELL-TRI: reproduce the lattice checks

Conjecture: among all stationary planar point configurations, the triangular lattice T maximises the Q-cell covered
fraction eta_Q(X, rho) for every rho > 1, minimises the mean interference-to-signal ratio MISR(X, alpha) for every alpha > 2,
and minimises the Voronoi-edge functional J(X) (J(T) = 10/9). See the card on /conjectures for the exact statement.

This folder reproduces, with the Python standard library only, the lattice parts U1 (eta_Q on lattices) and U3 (J on
lattices) of the engine's first cases on a smaller grid. The full computation (grid step 0.01, 7951 lattices, local
refinement, MISR on lattices (U2) and the periodic searches U4, U5 with k = 2..6 points per period, two independent codes)
was run on a cluster and is not reproduced here.

Run (about 1 s for step 0.05, about 6 s for step 0.02):

    python3 -I qcell_lattice_check.py 0.05
    python3 -I qcell_lattice_check.py 0.02

What it does:
- Unit-area lattices with tau = a + i b, 0 <= a <= 1/2, b from the arc a^2 + b^2 = 1 (included, so T is a grid point) to 2.0.
- U1: for rho in {1.1, 1.2, 1.5, 2, 3, 6, 20}, the area of the Q cell of the origin (intersection of Apollonius disks)
  exactly, by Green's theorem on the bounding circle arcs; a second method (polar integral, midpoint rule, 20000 angles)
  at T and at the best lattice with |tau - T| > 0.05 gives the error bar. Verdict YES if T is the argmax and the margin
  over the best far lattice exceeds 10 x the two-method error.
- U3: J of the lattice from its Voronoi cell (half-plane clipping; exact Simpson rule on each edge); checks J(T) = 10/9,
  J(square) = 4/3 and that T is the argmin.

Expected output (step 0.02): every rho YES with argmax T; far margins 1.69e-4 (rho 1.1) to 6.77e-4 (rho 3), equal to the
engine's full-grid margins because the best far lattice (0.46, 0.90) is on both grids; U3 argmin T, far margin 1.99e-3;
last line "ALL CHECKS PASSED".

Range: lattices only, the grid above, the seven listed rho. This is evidence, not a proof; nothing here concerns
non-lattice configurations.

Requirements: Python 3, standard library only.
