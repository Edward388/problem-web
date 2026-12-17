# ZEITLIN-4: reproducing the computations

Euler–Zeitlin equations on the sphere: W in su(N), dW/dt = [P, W], Δ_N P = W, with Δ_N the Hoppe–Yau Laplacian
(eigenvalue −l(l+1) on the spin-l summand W_l, l = 1..N−1).

## Files
- `src/zeit_check.py N T seed`: one orbit; prints |W_odd|² = |W_1 + W_3 + …|² and |W_1|² along it. For N = 4 both
  stay constant (the Hamiltonian is a combination of the quadratic Casimirs of su(2) ⊂ sp(2) ⊂ su(4)); for N = 5 the
  first wanders.
- `src/zeitlin.py N T seed`: finite-time Lyapunov exponent (Benettin, renormalisation every unit time, DOP853,
  rtol 1e-11) at t = T/4, T/2, T for two initial separations, and the drift of the energy and of the spectrum.
  The state is projected back onto skew-Hermitian traceless matrices after every unit step: without it round-off leaves
  su(N), where the flow is unstable, and long runs at N ≥ 5 blow up (a fault found and fixed on 2026-12-17).
- `jobs/zeit2.sbatch`: array task = N (3..8), six seeds, T = 8000 (`sbatch --array=3-8 jobs/zeit2.sbatch`).
- `results/zeit2_all.txt`: the engine's run (2026-12-17).

## Run (laptop, seconds)
    cd src && python3 zeit_check.py 4 200 1 && python3 zeitlin.py 5 1000 1

## Range checked
N = 3, 4: λ(t) halves when t doubles (2000 → 4000 → 8000) in all 12 orbits (λ(8000) 0.0005–0.0009);
N = 5, 6, 7, 8: λ(t) constant from t = 2000 to 8000 in all 24 orbits (λ(8000) 0.0057–0.0129); energy drift ≤ 4e-13,
spectrum drift ≤ 6e-11 in every run.
