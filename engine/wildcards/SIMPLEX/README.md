# SIMPLEX-ENTROPY: proofs and evidence (Wildcards candidate)

Status: candidate conjecture (Wildcards, provisional). Origin: Sharpened. It sharpens the conjecture of Bilyk, Ferizović, Glazyrin, Matzke,
Park and Vlasiuk (*Optimal measures for multivariate geometric potentials*, arXiv:2303.14258; the conjecture may already appear in their
*Potential theory with multivariate kernels*, arXiv:2104.03410, which we have not read in full) that the uniform measure on the sphere
S^(d-1) maximises E Vol^s among measures on the sphere for 0 < s < 2, by moving the problem from the sphere to all of R^d at fixed
variance, adding the logarithmic endpoint s = 0, and locating the switch between interior and spherical maximisers.

Inspired by: an imagined universe whose only force is a three-body force (Our vision / speculation: a "free probability of simplices",
in which the semicircle law is the first member of a family of sphere shadows). The mathematics below does not depend on this picture.

"Proved" on this page means: checked independently by two AI agents (each wrote its own proof before reading the other); not peer reviewed.

## 1. Statement

Let d >= 1 be an integer and 0 <= s < 2. For a probability measure mu on R^d with finite second moment let X_0, ..., X_d be i.i.d. with law mu and let
Delta be the d-volume of their convex hull. Put Var(mu) = E|X - EX|^2 and

- F_s(mu) = (1/s) log E Delta^s - (d/2) log Var(mu) for 0 < s < 2,
- F_0(mu) = E log Delta - (d/2) log Var(mu).

F_s is invariant under translations, rotations and dilations. **Conjecture.** The supremum of F_s is attained, the maximiser is unique up to
these maps, and it is the law with density proportional to (1 - |x|^2)^(beta*) on the unit ball, with

    beta*(d, s) = 1/d - (d + s)/2,

when d < d_c(s), and the uniform measure on the unit sphere when d >= d_c(s), where

    d_c(s) = ((2 - s) + sqrt((2 - s)^2 + 8))/2,  the positive root of d^2 + (s - 2) d - 2 = 0   (d_c(0) = 1 + sqrt 3 = 2.732..., d_c(1) = 2).

For integer d only d = 2 switches, at s = 1.

For integer d: d = 1, the law (1 - x^2)^((1-s)/2) (s = 0: the semicircle); d = 2, the law (1 - |x|^2)^(-(1+s)/2) for 0 <= s < 1 and the
uniform circle for 1 <= s < 2; d >= 3, the uniform sphere for every s in [0, 2) (d_c(s) < 3 for all s >= 0). For d >= 3, and for d = 2 with 1 <= s < 2, a positive answer
implies the open sphere conjecture of Bilyk et al. for k = d + 1 points (a sphere-supported maximiser over R^d also maximises over measures on
the sphere, because centring a measure on the sphere lowers its variance). In d = 2 and s < 1 the answer on R^2 is not the circle.

The shape of the statement (an absolutely continuous equilibrium below a threshold, condensation on a sphere above it) is known for two-point
Riesz-type energies with quadratic confinement: Carrillo and Huang (arXiv:1602.06615), Chafaï, Saff and Womersley (arXiv:2206.04956), Chafaï,
Matzke, Saff, Vu and Womersley (arXiv:2405.00120). What is new here is the (d+1)-point simplex kernel and the threshold curve d_c(s).

Shadow reading: (1 - |x|^2)^beta on B^d is the orthogonal projection to R^d of the uniform measure on the unit sphere of R^n with
n = 2 beta + d + 2. At beta* this gives n = 2 + 2/d - s; the switch d = d_c(s) is exactly where n = d, i.e. where the shadowing sphere is the
sphere of R^d itself.

## 2. How far it is known

Range: integer d >= 1, s in [0, 2).

| cell | cases |
|---|---|
| Known yes | none found in a source we opened. (d = 1 is a pair energy; explicit equilibria of this type are in Carrillo and Huang, arXiv:1602.06615, whose abstract calls them expected global minimisers.) |
| Known no | none |
| Proved by us | d = 1, every s in [0, 2): Lemma 0 below (two readers; probably classical, no source found). No other case in full; partial results inside the open cases: Lemma 1 (beta family, all d, all s) and Lemma 2 (d = 2, s = 0, first-order condition). |
| Open | d = 2, s in [0, 1); d = 2, s in [1, 2); d = 3, s in [0, 2); d = 4, s in [0, 2); every d >= 5, s in [0, 2). |

Boundary s = 2 (outside the range): every balanced isotropic law is a maximiser (Bilyk et al., Theorem 5.3, which also covers measures on
R^d with unit second moment); in the beta family F_2 is constant.

## 3. Lemma 0 (d = 1; proved, two readers)

For 0 <= s < 2 the supremum of F_s over laws on R with finite second moment is attained, uniquely up to translation and dilation, at
mu* = c (1 - x^2)^((1-s)/2) on [-1, 1] (s = 0: the semicircle; s = 1: the uniform law).

*Proof.* Let K(t) = |t|^s (s > 0) or log|t| (s = 0) and I(mu) = E K(X - Y). F_s is translation and dilation invariant and, at fixed variance,
increasing in I, so it suffices to show I(mu) <= I(mu*) for every centred mu with the same second moment v* as mu*, with equality only at mu*.
(i) K is conditionally negative definite: for a signed measure nu of total mass 0 with finite second moment (and finite logarithmic energy
when s = 0), the double integral of K(x - y) against nu x nu is <= 0, with equality only for nu = 0 (Schoenberg; for 0 < s < 2 from
|t|^s = c_s * integral of (1 - cos t xi)|xi|^(-1-s) d xi with c_s > 0; for s = 0 from positivity of the logarithmic energy on mass-zero
measures). (ii) The potential U(x) = integral of K(x - y) dmu*(y) equals A + B x^2 on [-1, 1] with B > 0 and is strictly smaller than
A + B x^2 for |x| > 1. (iii) With nu = mu - mu*: I(mu) = I(mu*) + 2 integral U dnu + I(nu); by (ii) the middle term is <= B(v* - v*) = 0 and by
(i) I(nu) <= 0, so I(mu) <= I(mu*), with equality only if nu = 0. QED.
Proof of (ii): by M. Riesz's identity (the integral of |x - y|^(alpha-1)(1 - y^2)^(-alpha/2) over [-1, 1] is constant for x in (-1, 1),
0 < alpha < 1) and analytic continuation in s, U is a quadratic polynomial A + B x^2 on [-1, 1] (s = 0 by differentiating in s); B = U'(1)/2 > 0;
for |x| > 1, U - B x^2 is strictly concave, so it stays below A. Standard input not re-derived by either reader: M. Riesz's identity.
Numerical check: deviation from A + B x^2 on [-1, 1] below 1e-10 for s in {0, 0.3, 0.5, 0.7, 1, 1.5, 1.9}; strict inequality at |x| = 1.2, 1.5, 2, 3.
Point masses (Var = 0) are excluded. This d = 1 case is a pair energy and is probably classical; we have not found a source that states it.

## 3b. Lemma 1 (beta family; proved, two readers)

Let mu_beta have density c (1 - |x|^2)^beta on B^d, beta > -1, and write a = d/2 + beta + 1 (so beta > -1 iff a > d/2). Then
E|X|^2 = (d/2)/a. Miles' moment formula in the form of Kabluchko, Temesvari and Thäle (arXiv:1707.02253, Proposition 2.8(a), real
order kappa >= 0) gives, with h = kappa/2 and N = (d+1)a - d,

    log E Delta^kappa = C(d, kappa) + log Gamma(N + (d+1)h) - log Gamma(N + dh) + (d+1)[log Gamma(a) - log Gamma(a+h)].

Hence, for 0 < s = kappa < 2,

    s dF_s/da = (d+1)[psi(N + (d+1)h) - psi(N + dh) + psi(a) - psi(a + h)] + s d/(2a).

**Claim.** dF_s/da = 0 at a* = 1 + 1/d - h, i.e. beta* = 1/d - (d+s)/2.

*Proof.* Put u = 1 + 1/d. At a = a* = u - h: a* + h = u, N + (d+1)h = u + 1, N + dh = a* + 1. By psi(x+1) = psi(x) + 1/x twice,
psi(u+1) - psi(u) = 1/u = d/(d+1) and psi(a*) - psi(a*+1) = -1/a*. So s dF_s/da = d - (d+1)/a* + d h/a* = d - (d + 1 - d h)/a* = 0,
because d a* = d + 1 - d h. QED.

s = 0: E log Delta = C'(d) + (1/2)[psi(N) - (d+1) psi(a)], so 2 dF_0/da = (d+1)[psi'(N) - psi'(a)] + d/a. At a* = 1 + 1/d one has
N = a* + 1 and psi'(a+1) - psi'(a) = -1/a^2, so 2 dF_0/da = -(d+1)/a*^2 + d/a* = 0.

s = 2: the same expression vanishes for every a, so F_2 is constant on the family.

The critical point lies in the family (a* > d/2) iff d^2 + (s - 2)d - 2 < 0, i.e. d < d_c(s). The identity holds for every real d > 0.

Not proved (numerical only): that a* is the only zero of dF_s/da on (d/2, infinity) and a maximum, and that dF_s/da < 0 on the whole range when
d > d_c(s) (so that the supremum over the family is the sphere limit beta -> -1). Checked on 4000-point grids for d in {1, 1.5, 2, 2.5, 2.7,
2.8, 3, 4, 5} and s in {0, 0.25, 0.5, 1, 1.5, 1.9} (36 pairs; all as stated). Standard input not re-derived: Proposition 2.8(a) of
arXiv:1707.02253, spot-checked by Monte Carlo (4 * 10^5 simplices, d = 2, 3, beta = 0, -1/2, z-scores at most 1.1).

## 4. Lemma 2 (d = 2, s = 0: first-order condition; proved, two readers)

Let mu have density (2 pi)^(-1)(1 - |x|^2)^(-1/2) on the closed unit disc (the shadow of the uniform measure on S^2) and
Phi(x) = E log Area(x, Y, Z), Y, Z i.i.d. mu. Then Phi(x) = c_0 + |x|^2/2 for |x| <= 1 and Phi(x) < c_0 + |x|^2/2 for |x| > 1.

*Proof sketch.* Area(x, Y, Z) = |Y - Z| dist(x, l)/2 with l the line through Y and Z, l = {<y, u> = p}. By the planar
Blaschke-Petkantschin formula, the line through two independent mu-points has a uniform direction u, independent of its offset p, and p has
the semicircle density (2/pi)(1 - p^2)^(1/2) on [-1, 1] (for (1 - r^2)^beta the offset density is proportional to (1 - p^2)^((4 beta + 3)/2);
the semicircle occurs exactly at beta = -1/2). The logarithmic potential of this semicircle is a^2 - 1/2 - log 2 on [-1, 1] and strictly below
it outside. For |x| <= 1, <x, u> lies in [-1, 1] for all u, so Phi(x) = const + E <x, u>^2 = c_0 + |x|^2/2; for |x| > 1 strict
inequality. QED. Standard inputs not re-derived: the planar Blaschke-Petkantschin formula and the logarithmic potential of the semicircle.

This is the first-order (Lagrange) condition for a maximiser at fixed second moment, with multiplier 1/2. It does not show that mu is a
local or global maximiser.

## 5. Evidence (checked ranges)

- Beta family: exact for all real d and s in [0, 2) (Lemma 1); uniqueness scans as in Section 3.
- d = 2, s = 0: the second variation at the shadow law is negative on mass- and moment-preserving perturbations with angular and radial
  modes of degree <= 6 (Monte Carlo, 3 * 10^6 pairs, 10 batches).
- d = 2, first-order condition of the circle: the defect sup(psi_s - tangent) is +0.248 (s = 0), +0.025 (s = 0.5), +0.004 (s = 0.9) and
  <= 0 for s in {1, 1.1, 1.5, 1.9} (quadrature on a 1200^2 grid): the circle fails the first-order condition exactly for s < 1, matching the
  switch d_c(1) = 2.
- d = 3, s = 0: the first-order condition at the uniform sphere holds within Monte Carlo error; the beta = -1/2 law is not critical
  (residual up to 0.040, Monte Carlo standard error 0.001); all 7 tested two-shell laws p U(r_1 S^2) + (1-p) U(r_2 S^2) lose to the single
  sphere (1.5 * 10^6 tetrahedra, common random numbers).
- No search outside the beta family yet beyond the local tests above and particle runs with N <= 48 points (one start each). One of these
  (d = 3, s = 0, N = 24) found a non-spherical 24-point configuration whose energy exceeds the best spherical one by 0.0017; finite-N values are
  far from the continuum, so this is probably a finite-size effect, but it is not settled.
- Pending: a particle test over N-point laws (d = 2, N <= 160; d = 3, N <= 64; s in {0, 0.5, 1, 1.5}) with predictions fixed before the
  runs; results will be added here. How it is judged (rule fixed before the results): a value above the sphere at one N is not a
  counterexample (for s = 0 the N-point maximum is non-increasing in N and never below the continuum value); the comparison is made at the
  same N against the best spherical configuration and through the N -> infinity extrapolation; a counterexample counts only if the empirical
  law itself (s > 0, exact formula) or a smoothed continuous law built from the configuration beats the sphere, and then this entry is
  withdrawn at once.

## 6. Why it is hard (barrier)

Every known proof that an equilibrium measure is extremal uses positive definiteness of a two-point kernel (Bochner, Schoenberg, Fourier
analysis, semidefinite k-point bounds) or, in d = 1, a free-probability identity. The simplex energy is a (d+1)-point kernel. Fixing all but
two inputs gives a two-point kernel that depends on mu itself; in d = 2, s = 0 it splits as log|x - y| plus a line-offset term g(p) that is
not negative definite, so even local maximality needs a new comparison between a line-geometric kernel and the planar Green function.
Bilyk et al. show that multi-input kernels of this type are not k-positive definite in general, and their semidefinite method settles only the
polynomial case s = 2.

## 7. Ladder

- Now: the (d, s) phase diagram above for k = d + 1 points.
- One rung up: k-input volume energies for 3 <= k <= d (triangle area in R^3 first): is every maximiser a sphere shadow, and is its shadow
  dimension given by a formula of the type n = 2 + 2/d - s?
- Top: a theory of multi-input energies in which extremal laws are sphere shadows, with phase boundaries between absolutely continuous and
  condensed maximisers, as for two-point Riesz energies.

## 8. Reproduce

`beta_crit.py` (Lemma 1 check, Monte Carlo check of the moment formula, uniqueness scans; about 30 seconds) and `family_J.py` (exact
values of F_s on the family) in this folder; Python 3 with numpy and mpmath.
