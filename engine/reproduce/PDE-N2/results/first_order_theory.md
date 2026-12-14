<!-- Excerpt from the Conjecture Engine research notes (window 6, attack/PDE_proof.md, sections 'Summary', '2. PDE-N2: first-order theory at the CLM point' and '3. PDE-D1'), copied unchanged. Paths like ~/a6eng_py/... are the cluster working folders of the original runs; scratchpad paths are the original local copies. The scripts named here are in engine/reproduce/PDE-N2/src (PDE-D2/src for d2prof.py, dynres.py, d2ana.py). -->

# PDE grade-1 candidates: proof / reduction attack (one of 4 agents)

Window 6, 2026-12-13, about 2 hours. Targets: PDE-N1 (crossing ladder), PDE-N2 (a = 0 separates ladder kinds),
PDE-N4 (index = number of extrema of k), PDE-D1 (rungs born at the delta end), for the gCLM / CCF family
w_t + a u w_x = u_x w, u_x = Hw. Notation as in nonlinear_pde.md section 2.1: profile equation
(beta X + aU) W' = (HW - 1) W, U = int_0^X HW, U1 = HW(0), local exponent k = (U1 - 1)/(beta + a U1),
c := beta + a U1 (so U1 - 1 = k c).

The engine does not answer questions. Below, "proved" means a hand derivation checked numerically, not a
refereed proof. Each item says which hypotheses it uses. No Lean, no Kamiak; small numpy runs on the Mac
(N <= 1024 dense eigenvalue problems), scripts in the scratchpad (not committed):
`/private/tmp/claude-501/s/784726090192/scratchpad/pde/{k1.py,k1b.py,kmax1.py,eigq.py}`; the formulas needed to rerun them are in this note.

## Summary

| target | outcome |
|---|---|
| PDE-N4 | **The structural lemma that was the barrier is proved** (turning-point identity, section 1). With it, the **mod-2 part of N4 follows** from an elementary orientation argument (bordered determinant), given a standard functional setting (H1)-(H2). Numerically confirmed: the linearisation has a real eigenvalue crossing 0 at the fold of k, at beta = 1.82633 vs fold 1.82641 (a = -1) and 1.23389 vs 1.2340 (a = -0.5). The eigenvalue is positive after the fold: 0.12434 at beta = 1.75, the same in three discretisations. What is left open is the **strong part**: every fold raises the index by exactly +1 (going down in beta) and no complex pair crosses. Corollary (same hypotheses): index(P_{beta_1}) is odd, so it is >= 1. |
| PDE-N2 | Not proved. **New exact first-order theory near a = 0**: k_a(beta) = 1/beta + a k_1(beta) + O(a^2) on compacts of (1/2, inf), with an explicit formula for k_1. Two results: **d beta_0/da at a = 0 equals 4 ln 2 - 4** (closed form, proved; matches the data to O(a^2)), and **k_1(beta) ~ 4 log(1/(beta - 1/2))** as beta -> 1/2 (heuristic derivation, numerics give a coefficient of 3.96-4.06). So on compacts both signs of a give a monotone map. The N2 dichotomy is decided only at the delta end, by the sign of a times this log coefficient. The heuristic prediction is 2 - k_max(a) ~ 4\|a\| log(1/\|a\|), with the fold at beta - 1/2 ~ \|a\|. It is not a proof, because the expansion is not uniform there (a/(beta - 1/2) = O(1)). |
| PDE-D1 | **Correction to the "rigorous part" in nonlinear_pde.md B.2:** the IFT argument shows that the rung *profiles* leave every compact neighbourhood of the CLM family. It does not show that the rung *exponents* beta_n(a) leave compacts of (1/2, inf). That conclusion needs the extra hypothesis that the continuum is a graph over beta (N1(i)) for small \|a\|. Fitting the three computed rungs beta_1(a) (a = -0.5, -1, -1.5) by a quadratic in a extrapolates to beta_1(0-) ≈ 0.57, not 0.5. So D1 is unsupported by the present data unless the curve bends sharply for \|a\| < 0.5. Needs runs at a in [-0.4, -0.05]. |
| PDE-N1 | Nothing decisive. Only pieces: index(beta_1) odd (from N4 parity); the first rung is the IFT/HQWW branch, with slope 4 ln 2 - 4 at a = 0. No reduction found: the continuum structure is not in the opened sources. |

No reduction of any of the four statements to a known theorem was found. The N4 parity reduction uses only
finite-dimensional linear algebra plus the lemma below, so it is self-contained. (It is the mechanism of the classical
turning-point exchange of stability. The classical source, Crandall–Rabinowitz 1973, was **not opened** and is not
relied on.)

---

## 2. PDE-N2: first-order theory at the CLM point

### 2.1 Formula
At a = 0 the continuum is explicit (CLM). With r = X^{1/beta} and phi = pi/(2 beta):
W_0 = -2 r sin(phi)/(1 + 2 r cos(phi) + r^2), HW_0 = 2(1 + r cos phi)/(1 + 2 r cos phi + r^2),
Z_0 = HW_0 - i W_0 = 2/(1 + e^{-i phi} z^{1/beta}), which is analytic in the upper half plane iff beta > 1/2.
For a ≠ 0, the quantity beta z Z' - Z(Z - 2)/2 is analytic in the upper half plane, with imaginary boundary part a U W'. So it equals
a(-H(UW') + i UW'), with no real constant because of decay. Differentiating at a = 0 and evaluating at z = 0
(Z_0(0) = 2, z Z_1' -> 0) gives U1_a = H(U_0 W_0')(0). Hence
  **k_1(beta) := dk/da|_{a=0} = H(U_0 W_0')(0)/beta - 2/beta^2 = -(2/(pi beta)) int_0^inf U_0 W_0' dy/y - 2/beta^2.**
On compact beta-sets in (1/2, inf), analyticity in a is supplied by Zheng's IFT branch (arXiv:2209.09886, read in
round 1). Here it is used only on compacts.

### 2.2 Closed form at beta = 1 (proved)
At beta = 1: U_0 = 2 arctan y, W_0' = -2(1 - y^2)/(1 + y^2)^2. Integration by parts with
(1 - y^2)/(1 + y^2)^2 = (y/(1 + y^2))', together with int_0^inf arctan y/(y(1 + y^2)) dy = int_0^{pi/2} theta cot theta d theta
= (pi/2) ln 2, gives int_0^inf arctan(y)(1 - y^2)/(y(1 + y^2)^2) dy = pi(2 ln 2 - 1)/4. Hence
  **k_1(1) = 4 ln 2 - 4 = -1.2274113, and d beta_0/da|_{a=0} = k_1(1) = 4 ln 2 - 4**
(from 1/beta + a k_1 = 1). Quadrature: -1.22741127447 (agrees to 3e-9). Data (results/out, N = 2048):
(beta_0(-0.05) - 1)/(-0.05) = -1.2227 and (beta_0(0.05) - 1)/0.05 = -1.2327, mean -1.2277. A further check:
a = -0.05 at beta = 0.768 gives k = 1/beta + a k_1 = 1.397, against computed 1.3972.
Novelty of this number: not checked (no search done; Lushnikov et al. 2010.01201 give beta_0(a) numerically, abstract only read).

### 2.3 Delta end (heuristic + numerics)
k_1 values (quadrature, mesh-converged to 1e-9): beta = 0.7: -2.130; 0.6: -2.226; 0.55: -1.512; 0.52: +0.534;
0.51: +2.649; 0.501: +11.154; beta - 1/2 = 1e-4: 20.12; 1e-5: 29.47. The per-decade slope is 8.66-9.36, i.e. the
coefficient is 3.96-4.06.
Heuristic: as beta -> 1/2, W_0 -> -pi delta(X - 1) (on X > 0), U_0 ≈ log((1 + X)/(1 - X)) regularised at width
~ pi(beta - 1/2). Integrating by parts, int U_0 W_0'/y ≈ -pi log(1/(beta - 1/2)). Hence
  **k_1(beta) = 4 log(1/(beta - 1/2)) + O(1).**
Consequences (outer expansion only):
* For |a| small and beta in a compact set, k' = -1/beta^2 + O(a) ≠ 0. **No fold and no second crossing on compacts, for either
  sign of a.** The N2 dichotomy lives entirely at the delta end.
* There, k ≈ 2 - 4 eps + 4 a log(1/eps) (eps = beta - 1/2). For a > 0, k passes 2: the monotone, unbounded type,
  consistent with a = 0.1 passing k = 2 at beta = 0.418. For a < 0, k has a maximum at eps* ≈ |a| with
  **2 - k_max(a) ≈ 4|a| log(1/|a|) + O(|a|)**.
* Caveat: at eps ~ |a| the ratio a/eps is O(1). The first-order term is then not uniformly dominant, and an inner
  problem must be solved. So this is a sharpened form of N2's "k_max(a) -> 2", not a proof. The prediction does not fit
  a = -0.25: first order puts the fold at beta ≈ 0.57, while the computed k_max = 1.392 is at beta ≈ 0.909. So the
  asymptotic regime is |a| << 0.25.

---

## 3. PDE-D1: what the rigorous part actually gives

B.2 claimed that "rungs must leave every compact beta-set as a -> 0-", rigorously by transversality. That is too strong. The
IFT (Zheng/Elgindi–Jeong) controls profiles in a neighbourhood of the CLM family. A rung profile at small |a| may have
beta in a compact set while lying far from the CLM profile, for example concentrated, or on a part of the continuum
reached after a turn in beta. Correct statement: **P_{a,beta_n(a)} (n >= 1) leaves every compact
neighbourhood of the CLM family in profile space.** If in addition the continuum is a graph over beta for small
|a| (N1(i)), the curve coincides with the IFT branch on compacts, and beta_n(a) -> 1/2 follows. So
**D1 ⟸ N1(i) near a = 0 + IFT.**
Data check: beta_1(-0.5) = 1.0867902, beta_1(-1) = 1.6057337, beta_1(-1.5) = 2.1261621. A quadratic fit gives
beta_1 ≈ 0.5695 + 1.033 |a| + 0.003 a^2, so the extrapolation is beta_1(0-) ≈ 0.57. Either the curve bends sharply on
|a| < 0.5 (possible: section 2.3 shows the asymptotic regime starts well below 0.25), or D1 is false and N1(i) fails near a = 0.
Decisive test: beta_1(a) at a = -0.4, -0.3, -0.2, -0.1 (high N near the delta end). Until then D1 should
carry "unsupported by extrapolation".

