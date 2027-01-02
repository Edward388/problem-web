# R76: landscape law for (-Delta)^m + V on the flat torus when 2m > d

Proof: engine/results/R76.md. The result is a theorem; this folder holds a sanity script only. It is NOT evidence and NOT part
of the proof.

## What the script does (Python 3 with numpy)
- A discrete analogue of part (c) for d = 1, m = 2: a ring of n points (n = 64, 128, 256, spacing 1/4), P = (D2)^2 + diag(V) with
  the periodic second-difference matrix D2, and 36 potentials (Bernoulli 0/100, Bernoulli 0/10^4, stiff point supports 10^6).
- It prints lambda_1 * max w, where w is the row sum of |P^{-1}| (the discrete absolute landscape). The lower bound >= 1 holds
  for every symmetric positive definite matrix; the observed upper values (at most about 1.43) only illustrate boundedness.

## Run

    python3 -I sanity_law.py

Under a second. Expected output: OUTPUT.txt (last line SANITY RUN DONE).
