<!-- Excerpt from the Conjecture Engine research notes (window 6, nonlinear_pde.md, 'Round 1, second pass': method, validation, evidence tables E1-E6), copied unchanged. Paths like ~/a6eng_py/... are the cluster working folders of the original runs; scratchpad paths are the original local copies. The scripts named here are in engine/reproduce/PDE-N2/src (PDE-D2/src for d2prof.py, dynres.py, d2ana.py). -->

## Round 1, second pass (2026-12-13): computations and deeper candidates

All computations ran on Kamiak (jobs a6_pdek, a6_pded, a6_pdeg, a6_pdeh, a6_pder, a6_pder2, a6_pdeb, a6_pdeh2), numpy only, code in `work/engine/research/code/pde/`, raw output in `code/pde/results/` (`dirout/` holds failed mode-B searches that collapsed to W = 0; not evidence).
Jobs a6_pdeb (beta-continuation, N = 6144/8192) and a6_pdeh2 (a = 0.1, 0.2, -0.25 arcs) were still running at the
end of this pass; their final output lands in ~/a6eng_py/pde/bcont and ~/a6eng_py/pde/hires on Kamiak.

### 2.1 Method (new, validated)

Equation: gCLM / Okamoto–Sakajo–Wunsch  w_t + a u w_x = u_x w,  u_x = Hw  (H has symbol -i sgn xi); CCF is a = -1
(w = theta_x).  Self-similar form w = (T-t)^{-1} W(x/(T-t)^beta)  (beta = 1 + lambda in the Wang et al. convention;
beta = -c_l/c_omega = gamma in the Huang et al. convention).  Profile equation for odd W:

    (beta X + a U) W' = (HW - 1) W,   U(X) = int_0^X HW,                                    (P)

and near X = 0 every solution with W ~ -sgn(X)|X|^k has  k = (U1 - 1)/(beta + a U1),  U1 = HW(0).

* Log-variable spectral method (`ladder.py`).  With X = e^xi and W odd, the Hilbert transform is a convolution in xi:
  HW(e^xi) = (1/pi) int (coth(xi - eta) - 1) W(e^eta) d eta, with symbol -i pi coth(pi sigma/2) + 2i/sigma for the
  part coth - sgn and an exact cumulative integral for sgn; U/X = int_0^inf e^{-t} HW(xi - t) dt.  Profiles with any
  local exponent k > 0 and any far-field decay X^{-1/beta} are smooth and exponentially decaying in xi, so the
  discretisation is spectral for the whole Hoelder family, not only for smooth profiles.  Newton (Gauss–Newton) with
  exact Jacobian matrices; continuation in a, in beta (mode A), in k (mode B), and pseudo-arclength in (beta, k).
* Smooth-class method (`rung.py`, trusted for k = 1 only): W = c B_k + r with B_k a closed-form odd function ~ x^k built from (x+i)^{-m}, whose
  H, U/X, x d/dx and Lambda^s are exact (Lambda^s (x+i)^{-m} = Gamma(m+s)/Gamma(m) i^s (x+i)^{-m-s}); r on the grid.
  Used for dissipation-balanced profiles: (beta X + aU) W' = (HW - 1) W - nu Lambda^s W with beta = 1/s.

Validation (all passed):
| test | result |
|---|---|
| CLM (a = 0) exact Hoelder family W = -2 r sin(phi)/(1 + 2 r cos(phi) + r^2), r = X^{1/beta}, phi = pi/(2 beta) | H error 4e-16 (beta = 1, 2; N = 2048, L = 100), 3e-15 (beta = 0.6, N = 8192); residual 1e-14 |
| odd analytic pair W = (4x^3 - 4x)/(1+x^2)^4 + 4x/(1+x^2)^2 (vanishing order 3) | H error 7e-16 |
| a = 1/2 exact profile (Lushnikov–Silantyev–Siegel / Chen: c_l = -c_omega/3, i.e. beta = 1/3) | beta_0(1/2) = 0.33333333333332 (N = 1024; N = 2048 differs by 1.3e-14) |
| CCF stable profile, Wang–Lai–Gómez-Serrano–Buckmaster arXiv:2201.06780: lambda = 1.18078 | beta_0(-1) = 2.18077766290 (N = 1024 vs 2048: 5e-15; independent smooth-class code N = 4096: 2.1807776643, diff 1.4e-9) |
| Lushnikov et al. a_c = 0.68907 (c_l changes sign) | beta_0(a) -> 0: beta_0(0.65) = 0.0775, continuation stops at a = 0.6826 with beta = 0.0132; linear extrapolation a_c ≈ 0.689 |
| Huang–Tong–Wang arXiv:2603.25104 Table 4.3, vanishing order k = 3 at a = 0.2 / 0.3: gamma = 0.0827 / -0.2061 | log-grid Hoelder branch from P_0: at a = 0.2 it reaches k = 2.649 at beta = 0.1443 (N = 4096), extrapolated k = 3 at beta ≈ 0.07 (HTW 0.0827); at a = 0.25 k = 2.88 at beta = -0.021, extrapolated ≈ -0.05 (HTW interpolated ≈ -0.06): consistent, so the HTW vanishing-order profiles lie on the same continuum.  (The smooth-class k = 3 code gives 0.376 at a = 0.1 vs HTW 0.2816; it is not trusted for k >= 3 and is not used.) |

### 2.2 Evidence table

E1. Stable smooth profile beta_0(a) (vanishing order 1), log grid, N = 1024 (L = 80) vs N = 2048 (L = 110):
| a | beta_0(a) | resolution difference |
|---|---|---|
| -1.50 | 2.7586510766714 | 1.1e-12 |
| -1.25 | 2.4701333880494 | 4e-14 |
| -1.00 (CCF) | 2.1807776628999 | 5e-15 |
| -0.75 | 1.8902009127865 | 3e-15 |
| -0.50 | 1.5977112640438 | 4e-16 |
| -0.25 | 1.3019558322900 | 5e-15 |
| 0 (CLM) | 1 (exact) | 0 |
| +0.25 | 0.6845136212507 | 4e-14 |
| +0.50 | 0.3333333333333 (exact 1/3) | 1e-14 |
| +0.65 | 0.0775326356270 | 4e-13 |
(all 51 values a = -1.5:0.05:1.0 in `results/out/`.)  The dissipation threshold of the stable CCF profile is
s_0 = 1/beta_0(-1) = 0.45855201.

E2. The Hoelder continuum.  Through every P_0(a) passes a one-parameter family of self-similar profiles P_{a,beta}
(beta continuous) with local exponent k(beta) = (U1 - 1)/(beta + a U1), W ~ -sgn(X)|X|^k.  Mode A (beta fixed) converges
to residual 1e-12..1e-14 for every beta tried, i.e. the family is genuinely one-dimensional for a != 0 (at a = 0 it is
the exact CLM family k = 1/beta).  Shape of k(beta) along decreasing beta (arclength, N = 4096, L = 60, residual < 1e-10):
| a | behaviour of k along the branch | analyticity strip of W(xi) |
|---|---|---|
| 0 | k = 1/beta exactly, increases to 2 as beta -> 1/2 | measured strip = pi(1/k - 1/2) (exact value), -> 0 at k = 2: concentration onto the odd delta profile (HTW Cor. 2.5, gamma = 1/2) |
| +0.25 | monotone increasing, k = 2.88 at beta = -0.021 (beta crosses 0 near k = 2.78) | 1.49 -> 0.22, slowly shrinking |
| +0.2 | monotone, k = 2 at beta = 0.2804, k = 2.649 at beta = 0.1443 | 0.20 at the last point |
| +0.1 | monotone, k = 2 at beta = 0.4180 (passes the a = 0 end point k = 2), k = 2.089 at beta = 0.4011 (run continuing) | 0.21 |
| -0.25 | rises to k_max = 1.39237 at beta ≈ 0.909, then decreases (k = 1.363 at beta = 0.877) | 0.23 |
| -0.5 | rises to k_max = 1.28423 at beta ≈ 1.233 (N = 6144), then decreases, crosses k = 1 again at beta = 1.0867902; reliable (far-field tail < 1e-6) down to beta = 1.078 | 1.53 -> 0.18 (N = 4096) |
| -1.0 | rises to k_max = 1.197398 at beta ≈ 1.826 (N = 6144 and N = 8192 agree to 3e-13), then decreases; crosses k = 1 again at beta = 1.6057337012; reliable down to beta = 1.546 (k = 0.9295, still decreasing) | 1.54 -> 0.16 at beta = 1.604 (N = 4096); W_min grows (concentration) |
| -1.5 | same shape: k_max = 1.15870 at beta ≈ 2.399, second crossing k = 1 at beta = 2.1261621; reliable down to beta = 2.004 | |

E3. Second crossing = Wang's first unstable CCF profile.  At a = -1 the second k = 1 crossing is at
beta_1 = 1.6057337012 (N = 6144, L in [-30, 40], residual 9e-14), i.e. lambda_1 = 0.6057337, against
lambda_1 = 0.60573 (arXiv:2201.06780, arXiv:2509.14185).  So the first unstable CCF profile has vanishing order 1
(W'(0) != 0) and lies on the same Hoelder continuum as the stable one; the two smooth profiles are the two points where
the continuum's local exponent equals 1.  (Wang et al. did not report W'(0) for this profile; they switched to the
normalisation W(0.5) = -0.05 and a third-derivative smoothness penalty.)  Known later values: lambda_2 = 0.471324224
(arXiv:2511.22819, HTML read), no smooth profile found there for lambda in [0.455, 0.4713] and peaks growing to ~40
near lambda = 0.455.  Our branch at a = -1 is reliable down to beta = 1.546 (k = 0.9295, decreasing, growing peak); below that the far-field
tail of the computed solution exceeds 1e-6 on the domain xi in [-30, 40] and the data are discarded, so the third
crossing (lambda_2) is not reached in this pass.

E4. Ladder law test (CCF, three known smooth profiles, all vanishing order 1): beta = 2.180777663, 1.605733701,
1.471324224.  Harmonic law 1/(beta_n - beta_inf) = s n + b fits with beta_inf = 1.25492, s = 1.7704 and predicts
beta_3 = 1.41138, beta_4 = 1.37744; geometric law beta_n - beta_inf ~ rho^n fits with beta_inf = 1.43032,
rho = 0.23374 and predicts beta_3 = 1.43991.  Both predictions lie below 1.455, consistent with the non-detection in
[0.455, 0.4713] of arXiv:2511.22819.  beta_3 decides between them (and fixes alpha_inf = 1/beta_inf: 0.797 vs 0.699).

E5. Dissipation-balanced (critical) branch from P_0 (smooth class, beta = 1/s, unknown nu, N = 2048 and 4096):
| a | s_0 = 1/beta_0 | sign of nu for s slightly above s_0 | branch followed to |
|---|---|---|---|
| -1.5 | 0.36249 | nu < 0 | s = 0.512, nu = -0.19 |
| -1.0 | 0.45855 | nu < 0 (nu(0.46055) = -0.00920 at N = 2048, -0.00905 at N = 4096) | s = 0.475, nu = -0.077 |
| -0.5 | 0.62590 | nu < 0 | s = 0.639, nu = -0.070 |
| +0.25 | 1.46089 | nu > 0 | s = 1.564, nu = +0.087 |
So for a <= -0.5 no smooth dissipation-balanced self-similar profile with real dissipation (nu > 0) bifurcates from
P_0 into s > s_0; for a = +0.25 one does (consistent with Ambrose–Lushnikov–Siegel–Silantyev arXiv:2207.07548:
singularities on the real line even for strong dissipation at a = 0, 1/2).

E6. Vanishing-order-3 smooth profiles at a = -1: none found near beta in [1.3, 2.1] (searches either collapse to the
trivial solution or fail).  Together with E3 this says the CCF ladder is not a vanishing-order ladder.

