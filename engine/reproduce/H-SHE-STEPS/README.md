# H-SHE-STEPS: reproduce the certified first case

Head: equal-step selective harmonic elimination (staircase of N equal steps) read as equal-weight quadrature for the
weight cos t on [0, pi/2]. (A) For all large N, no strictly ordered angles 0 < theta_1 < ... < theta_N < pi/2 cancel
all odd harmonics 3, 5, ..., 2N - 1 (single-phase list). (B) For every N, some strictly ordered angles cancel the first
N - 1 odd harmonics above the fundamental that are not multiples of 3 (three-phase list 5, 7, 11, 13, ...).

## Run

    python3 -I verify_she_steps.py              # all checks, standard library only, under a minute
    python3 -I verify_she_steps.py yes1         # single-phase existence, N = 2..9
    python3 -I verify_she_steps.py yes3         # three-phase existence, N = 2..20
    python3 -I verify_she_steps.py no1 10 11    # single-phase non-existence, chosen N in 10..14

Requirements: Python 3 (standard library only). The last line is ALL CHECKS PASSED (exit code 0) or SOME CHECK FAILED.

## What is checked (exact arithmetic; floats only to find approximate solutions)

- yes1 / yes3: at a stored rational s = mN, a Krawczyk certificate on the ORIGINAL equations
  sum_k T_n(x_k) = 0 (n in the list), sum_k x_k = s, x_k = cos theta_k, in exact Fractions. The slope matrix is enclosed
  with Markov's bound |T_n''| <= n^2 (n^2 - 1)/3 on [-1, 1]. The certified box has half-width 2^-80, lies in (0, 1) and
  keeps the nodes strictly ordered, so a strict solution exists at that m. The single-phase starting nodes come from the
  exact node polynomial (see no1); the three-phase starting angles are stored to 4 decimals (she_steps_certificates.json).
- no1: single-phase N = 10..14. With s = mN, the odd power sums of the x_k are fixed multiples of s; this gives a linear
  system for the elementary symmetric functions with determinant D(s) (degree N(N-1)/2), and a node polynomial whose
  correctness is checked by an exact polynomial identity. Moving (0, 1) to (0, inf), a strict solution at s with
  D(s) != 0 makes the Bezoutian Bz(s) of (Fh, t Fh') positive definite. For each stored closed rational interval [a, b]
  and integer vector v, all Bernstein coefficients of v^T Bz(s) v on [a, b] are checked to be <= 0, and the intervals
  are checked to cover [0, N] with no gap (54-59 intervals per N).

## Not machine-checked (stated plainly)

- Openness across the roots of D(s): the set of s with a strict solution is open (the map theta -> (P_1, P_3, ...,
  P_(2N-1)) of odd power sums of cos theta_k has a Vandermonde-type Jacobian, nonsingular at distinct nodes in (0, 1)),
  and D has finitely many roots, so a solvable s cannot hide at a root of D. This step is a short written argument; it
  has been proved a second time, independently, in a fresh session that saw only the statement (which also proves that
  D is a nonzero polynomial of degree N(N-1)/2 for every N >= 2).
- The Bezoutian congruence (a strict solution makes Bz(s) positive definite) is textbook-level; it is not re-proved here.
- Python integer and Fraction arithmetic and the floating-point library used only for searching are trusted.

## Range and results (the full search, not re-run by this script)

- Single-phase: strict solutions exist for N = 2..9 (two independent codes), none for N = 10..14 (two independent codes
  for the non-existence: a complex-disc exclusion code and the Bezoutian code whose vectors are stored here).
  N = 2 by hand: M = (sqrt3/4, 3/4) u (3/4, sqrt3/2). N >= 15 not computed.
- Three-phase: strict solutions exist for N = 2..20 (two independent codes). N >= 21 not computed.
- Single-phase m-windows (7 digits): N = 3: 0.3383959-0.3393580, 0.5490927-0.6905703, 0.8020576-0.8187374;
  N = 4: 0.4487342-0.4493952, 0.6073038-0.6767977, 0.8029593-0.8064795; N = 5: 0.5146824-0.5151576,
  0.6423910-0.6863527, 0.7996141-0.8003375; N = 6: 0.5588007-0.5591609, 0.6860868-0.6948756, 0.7970499-0.7972317;
  N = 7: 0.5904465-0.5907311, 0.7026515-0.7050819; N = 8: 0.7129882-0.7136293; N = 9: 0.7207392-0.7209219.

## Files

- verify_she_steps.py: the checks above.
- she_steps_certificates.json: single_no (N = 10..14: [a, b, v] with a, b rational strings, v integer strings);
  single_yes_s0 (N = 2..9: rational s inside a window); three_yes (N = 2..20: rational s and approximate angles in degrees).
