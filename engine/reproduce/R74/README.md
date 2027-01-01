# R74: spawning stock at MSY is at most half the unfished stock

Proof: engine/results/R74.md. This script is a numerical sanity check, not part of the proof.

## What the script checks (Python 3 standard library only)
- A generic equilibrium-yield routine for piecewise-constant life histories (exact integrals on each piece) and a
  grid search plus golden-section refinement of the maximiser of Y(F) = F S(F) N(F)/phi(F).
- The examples of R74.md sec. 4: parts (b) and (c) of the Theorem (both sets of examples), and the one-agent examples
  showing that (H1) and (H2) cannot be dropped; each compared with its closed form.
- Part (a) on 300 random life histories satisfying (H2) (2 to 7 pieces, leading immature pieces, selectivity-to-maturity
  ratio nonincreasing) with Beverton-Holt, Ricker or Shepherd (delta <= 1) recruitment: the largest S(F*)/S_0 found must be
  at most 1/2 (seed 74).

## Run

    python3 -I r74_check.py

About 5 s. Expected output: OUTPUT.txt (last line ALL PASS; largest random S(F*)/S_0 = 0.496024).
