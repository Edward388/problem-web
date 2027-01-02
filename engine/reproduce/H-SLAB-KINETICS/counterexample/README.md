# H-SLAB-KINETICS: counterexample to the "if" side (n = 2)

The head asked whether, in a fixed dimension n >= 2, a rate law is slab-dominant (the flat slab at least as effective as every
convex body at equal Aris length, at every Aris modulus) if and only if it is nondecreasing. This folder checks the counterexample
that refutes the "if" side in n = 2.

## The counterexample
- Rate law W1(u) = 0.3 * 101 u/(1 + 100 u) + 0.7 * Hill(u)/Hill(1), Hill(u) = u^32/(0.9^32 + u^32). W1 is increasing on [0, 1],
  W1(0) = 0, W1(1) = 1, continuous and locally Lipschitz, so it is in the class of the head and the steady state is unique.
- Body: the symmetric trapezoid {0 <= x <= 60, |y| <= s(x)}, s(x) = 0.45 + (2.5 - 0.45) x/60 (half-thickness 0.45 -> 2.5), convex.
- phi = 1, so the Aris modulus equals the Aris length: Phi = L = area/perimeter = 1.405096.
- Result: effectiveness of the trapezoid 0.41770672, of the slab at the same Phi 0.41183427, gain +1.4259%
  (three discretisations of orders 4, 6, 8 with two maps agree to about 1e-9 in eta; the slab value is exact to about 1e-12).
- Cause: the face flux q(h) of the W1 slab (phi = 1) is not concave in the half-thickness h; it is convex for h in about 1 to 2
  (the centre value falls through the steep Hill switch at u = 0.9 into the flat saturated part). A thin body whose local
  half-thickness spreads over this window gains over the slab of the same Aris length (Jensen; thin-limit gain about 2.2%).
- Largest gain found (coarse search over symmetric trapezoids with W = 60, not run by this script): +1.489% at half-thickness
  0.45 -> 2.8, Phi = 1.540.

## How it was found and checked
The law W1 was chosen after the fact, from a scan of 96 two-plateau laws for the largest thin-limit gain; it was not predicted.
The predictions committed before computing (that pure Hill laws with exponent 4 or 8 would already give a non-concave slab flux)
failed: their slab flux is concave. The counterexample was then computed by two codes of the engine (finite differences on a
Cartesian grid; finite elements on a mapped mesh: gain +1.45% for half-thickness 0.456 -> 2.523) and reproduced by an uninvolved
agent with a third code of a different kind, the one in this folder (Chebyshev collocation across the thickness, high-order
finite differences along the length, Newton). Its values for the other codes' shape agree with theirs within their error bars.

## Run
Python 3 with numpy and scipy.

    python3 counterexample.py validate             # slab solver with f = u against tanh(phi h)/(phi h)
    python3 counterexample.py run 100x16 6         # one resolution per call: Nz x Ne, order P, optional map parameter alpha
    python3 counterexample.py run 200x24 6
    python3 counterexample.py run 400x32 6
    python3 counterexample.py run 800x40 6
    python3 counterexample.py run 1200x48 6
    python3 counterexample.py run 800x40 8 0.7
    python3 counterexample.py run 1600x40 4
    python3 counterexample.py table                # convergence table from results.txt

Each call takes under about 12 s; finished resolutions are stored in results.txt and skipped on a rerun. OUTPUT.txt is the
output of these commands.

## What this shows and does not show
Numerical evidence in double precision, not a computer-assisted proof. Checked range: n = 2, one law (W1), symmetric trapezoids,
phi = 1 (W = 60 here; W = 30, 60 and 240 in the engine's runs). The gain (0.0059 in eta) is more than 10^6 times the differences
between the discretisations (about 1e-9). A proof would combine the thin-body limit (not proved) with a rigorous 1-D quadrature of the slab flux.
