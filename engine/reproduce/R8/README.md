# R8: reproducing the numerical runs

Result R8: for $\alpha/\pi$ irrational, iterating the angle operator $\Phi_\alpha(K) = \operatorname{conv}\{a_K \ge \alpha\}$ rounds every planar
convex body. Proof: `../../results/R8.md`. The proof uses no computation; this script only reproduces the rational-$\alpha$ runs quoted there.

Requirements: Python 3 and numpy. Runs in a few seconds.

## Run

```
python3 ac.py
```

## What it computes

- Square and equilateral triangle, five values of $\alpha$, 60 steps of $\Phi_\alpha$ on support functions sampled at 4096 normal angles.
- Grid snapping: $\beta = (\pi - \alpha)/2$ is rounded to a multiple of $2\pi/4096$, so every run is at a rational $\alpha/\pi$
  (denominator dividing 4096), including the last value in the list. The printed `alpha/pi` is the snapped value
  (0.5000 exactly for $\pi/2$; 0.3330 = 682/2048 for $\pi/3$). These runs are evidence for the rational case only and say nothing about irrational $\alpha/\pi$.
- The printed number at step $n$ is $\rho_c = \max h_c / \min h_c$ at the Steiner point $c$ of the sampled support function: an upper bound for
  $\rho^*$ (the minimum over all centres), not $\rho^*$ itself. Numerical floor about $10^{-4}$.
- Units: angles in radians; each iterate is rescaled to $\max h = 1$ (the ratio is scale invariant).

## Expected output (2026-12-23), first line

```
square alpha/pi=0.5000 0:1.41421 1:1.17157 2:1.10961 5:1.05291 10:1.02846 20:1.01480 40:1.00756 60:1.00509
```

Range: steps $n \le 60$ only.
