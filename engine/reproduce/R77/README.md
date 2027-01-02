# R77: a non-concave slab flux forces a convex pellet above the slab

Proof: engine/results/R77.md. The result is a theorem; this folder holds an illustration only. It is NOT part of the proof.

## What the script does (Python 3 with numpy)
- Computes the slab face flux Q_f(x) (phi = 1) by quadrature in the centre value for three laws: W1 (the law of the
  H-SLAB-KINETICS counterexample), u^2 and the Langmuir-Hinshelwood law 11u/(1+10u).
- Prints the half-thickness window where the discrete slope of Q_f increases (the hypothesis of R77): about [0.93, 2.07] for
  W1 on this grid, none for the two controls.
- Prints the thin-body Jensen excess E Q(H)/Q(E H) - 1 for H uniform on [0.456, 2.523]: +2.23%, the thin limit of the
  trapezoid counterexample (the 2-D computation of that trapezoid, +1.4259% at Aris modulus 1.4051, is in
  engine/reproduce/H-SLAB-KINETICS/counterexample).

## Run

    python3 -I r77_check.py

A few seconds. Expected output: OUTPUT.txt (last line CHECK DONE).
