# R81 reproduce: a numerical lattice solution at c = sqrt 2 and the identities of the theorem

r81_check.py (Python 3 standard library only, under a second):

    python3 -I engine/reproduce/R81/r81_check.py

Evidence only, not part of the proof. The theorem is about every lattice solution w_{k-1} = w_k H_w(k); whether one
exists is open. The script iterates the absolute-difference map on lattice mixtures of exponentials (in rate space
w -> w H_w, normalised) at c = sqrt 2 on the window k in [-30, 170] for 110 steps, starting from weights with the
inherited right tail 2^(-k). It then prints: the relative residual of the lattice equation on the bulk; strict
log-concavity (C1); 2^k w_k increasing towards a limit (C2); a moment below alpha (C3); the modulus of the first
Fourier coefficient Gamma(alpha - 2 pi i / ln c) / Gamma(alpha) (C4: nonzero but tiny); P(|Y1 - Y2| > t) from the
pairwise two-clock formula against P(cX > t), and a Monte Carlo check with 100000 pairs (C5).

Expected output: OUTPUT.txt.
