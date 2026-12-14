<!-- Excerpt from the Conjecture Engine research notes (window 6, nonlinear_pde.md, 'PDE-D2 check'), copied unchanged. Paths like ~/a6eng_py/... are the cluster working folders of the original runs; scratchpad paths are the original local copies. The scripts named here are in engine/reproduce/PDE-N2/src (PDE-D2/src for d2prof.py, dynres.py, d2ana.py). -->

## PDE-D2 check (2026-12-13)

Wording: PDE-D2 is a conjecture sharpening the question Castro–Enciso–Fernández (2026) pose in their §1.2. It is not
an answer and not a proof; the grounds are numerical only. Code: `code/pde/d2prof.py` (profile solver, square
Newton on an asymmetric log grid), `code/pde/dynres.py` (dynamic-rescaling time evolution from the CEF datum),
`code/pde/d2ana.py` (analysis). Kamiak jobs a6_pdeD2 (32119425, 32 CPUs) and a6_pdeD2b (32119568, 8 CPUs). Local
copies: `code/pde/results/d2/`, `code/pde/results/dyn/`.

### 1. beta_0(-1) and 1 - 1/beta_0: resolution, truncation, independent methods

Log-variable spectral solver (X = e^xi, grid [-Ll, Lr], N points, mode B with k = 1; final residual <= 4e-14 in every run):

| N | [-Ll, Lr] | h | beta_0(-1) | 1 - 1/beta_0 |
|---|---|---|---|---|
| 1024 | [-30, 70] | 0.098 | 2.180777662899486 | 0.5414479811434 |
| 2048 | [-30, 70] | 0.049 | 2.180777662899488 | 0.5414479811434 |
| 4096 | [-30, 70] | 0.024 | 2.180777662899498 | 0.5414479811434 |
| 8192 | [-30, 70] | 0.012 | 2.180777662899499 | 0.5414479811434 |
| 4096 | [-30, 110] | 0.034 | 2.180777662899484 | 0.5414479811434 |
| 4096 | [-25, 55] | 0.020 | 2.180777662859414 | 0.5414479811349 |
| 4096 | [-40, 90] | 0.032 | 2.180777662899855 | 0.5414479811434(5) |
| 8192 | [-40, 100] | 0.017 | 2.180777662899854 | 0.5414479811434(5) |

- Resolution, N = 1024 to 8192 at fixed truncation: changes <= 1.3e-14.
- Right truncation, Lr = 55 to 110: no effect above 1e-14.
- Left truncation: this is the only visible error, and it is the size of the left tail W ~ e^{xi}. Ll = 25 moves β₀ by 4.0e-11, Ll = 30 by 3.7e-13, and Ll = 40 by below 1e-15. The earlier symmetric run (N2048, L = 60) gave 2.1807776628998568.
- Best value: **β₀(−1) = 2.18077766289985(5)** and **1 − 1/β₀ = 0.54144798114345**. These are 14 significant digits within this method. The 12 digits 2.18077766289(9) are stable across every truncation with Ll >= 30.

Independent methods:
- **(a) Smooth-class solver `rung.py`.** It writes W = c·B_1 + r, with an exact closed-form leading part and the operators applied exactly to it; this is a different discretisation, normalisation and unknown set. It gives β₀ = 2.1807776643 (N = 4096, [−12, 80]) and 2.180777697 (N = 2048). The N = 4096 value differs by 1.4e-9 from the log grid, so the two agree to 9 digits.
- **(b) Time evolution (dynamic rescaling) from the CEF datum.** The datum is w₀ = θ₀', θ₀ = 1/(1+x²), with w = A(t) Ω(x/ℓ(t), τ). The normalisations keep the slope at 0 and ∫Ω dξ fixed, and β_dyn = −c_l/c_w. The evolution does not use the profile equation, and it starts from the actual datum. Results:
  - β_dyn(τ) = 2.13930, 2.17867, 2.18068, 2.18077357, 2.18077749, 2.18077765(4), 2.18077765(7) at τ = 5, 10, …, 35.
  - Closest approach: |β_dyn − β₀| = 2.6e-9 (N4096, [−40, 140]), 3.9e-9 (N4096, [−60, 110]) and 9.0e-9 (N8192), all at τ ≈ 32–33.
  - After τ ≈ 35 the value drifts by 1e-8 to 1e-6. This happens when the self-similar front ξ ≈ βτ reaches the right sponge, so it is a truncation effect of the run, not of the limit.
  - In short, this method agrees to 8–9 digits: β_dyn → 2.1807776(6).
- **(c) Literature.** Wang–Lai–Gómez-Serrano–Buckmaster arXiv:2201.06780 give λ₀ = 1.18078, i.e. β = 2.18078 (agrees to 6 digits). Eggers–Fontelos 2020 (Nonlinearity 33, 325; author copy opened) give α = 1.17712 for the same equation (their eq. (7), θ_t = H(θ)θ_x; β = 1 + α = 2.17712). Their value differs from ours in the 3rd digit (0.17%); they solved a finite-difference third-derivative condition.

**Agreement.** All three of our methods agree on β₀(−1) = 2.1807776(6) and 1 − 1/β₀ = 0.5414479(8), i.e. 8 significant digits. Within one method the agreement is 14 digits.

### 2. Castro–Enciso–Fernández, arXiv:2609.37232 (v1, HTML full text opened)

Their paper has no item labelled "open problem 1". The question PDE-D2 sharpens is the one in §1.2 ("Related results and further questions"), quoted here verbatim from the HTML; mathematics is rendered from the alttext:

> "A natural next question is whether the gap between 2/5 and 2/3 in Theorem 1.1 can be narrowed. [...] A concrete
> goal is to find γ ∈ (0,1) and 0 < ε ≪ 1 such that sup_{0≤t<T} ‖θ(t,·)‖_{C^α} < ∞ for 0 < α ≤ γ − ε,
> lim_{t↑T} [θ(t,·)]_{C^β} = +∞ for γ + ε ≤ β < 1. For the initial datum in Theorem 1.1, we expect that such a
> certification would give γ − ε > 1/2, although this is not established here. For other smooth initial data, we
> expect Hölder thresholds below 1/2, as suggested by the unstable profiles discussed above. Certifying either
> assertion requires control of the dynamics approaching T, not merely an accurate numerical profile or estimates on
> a fixed compact subinterval of [0,T)."

The proven bounds:
- **Theorem 1.1.** The datum is θ₀(x) = (1+x²)^{-1}, the equation is θ_t − uθ_x = 0 with u = Hθ, and the solution is unique, maximal and smooth.
  - "(i) 4/3 ⩽ T ⩽ 2."
  - "(ii) For every 0 < α ⩽ 2/5, sup_{0⩽t<T} ‖θ(t,·)‖_{C^α(ℝ)} + sup_{0⩽t<T} ‖u(t,·)‖_{C^α(ℝ)} < ∞."
  - "(iii) For every 2/3 ⩽ β < 1, lim_{t↑T} [θ(t,·)]_{C^β(ℝ)} = lim_{t↑T} [u(t,·)]_{C^β(ℝ)} = +∞."
- **Theorem 5.1 (iii).** The quantitative form gives [θ]_{C^{2/5}}, [u]_{C^{2/5}} ≤ 5^{8/5}/2.
- **Theorem 5.1 (v).** A lower bound c (log(4m(t))/log 4)^{1/9} for the C^{2/3} seminorms.

So the threshold γ* = sup{α : θ bounded in C^α up to T} satisfies 2/5 ≤ γ* ≤ 2/3. The earlier D2 text wrote "2/5 < γ* ≤ 2/3"; that should read 2/5 ≤ γ* ≤ 2/3.

Two remarks from the paper itself:
- §1 says that the unstable CCF self-similar profiles "predict scalar cusp exponents below 1/2" (citing Eggers–Fontelos 2020, Lushnikov–Silantyev–Siegel 2021, and the Wang et al. papers).
- Remark 1.2 says the theorem "neither proves nor disproves the C^{1/2} conjecture" of Silvestre–Vicol.

**What the conjecture predicts, and what would have to be proved.** For the single datum θ₀ = 1/(1+x²) of CEF Theorem 1.1, PDE-D2 conjectures that the Hölder threshold in CEF's §1.2 question has an exact value: γ* = 1 − 1/β₀(−1) = 0.54144798.
- Here β₀ is the scaling exponent of the stable smooth self-similar CCF profile P₀ (equivalently 1 − s₀, with s₀ = 1/β₀ the threshold at which fractional dissipation Λ^s balances the self-similar blow-up).
- The meaning of "sharp" is that the statement should hold with ε = 0: θ(t) and u(t) stay bounded in C^α up to T for every α ≤ γ*, and the C^β seminorms diverge for every β ∈ (γ*, 1).
- The bounded side includes the endpoint α = γ*. The reason: an exactly self-similar θ = (T−t)^{β−1}Θ(x/(T−t)^β) with far field |X|^{1−1/β} has C^μ seminorm ~ (T−t)^{β(1−μ)−1}, and the exponent is 0 at μ = γ*. Whether corrections add a logarithm at the endpoint is part of the conjecture to be checked.
- The value is consistent with CEF's proven window [2/5, 2/3], and with their stated expectation "γ − ε > 1/2" for this datum.
- Our evidence is numerical:
  - the profile value to 14 digits (one method) and 8 digits (three methods);
  - the dynamic-rescaling evolution from this very datum, which converges to P₀ (β_dyn → β₀ to 3e-9);
  - the far field it builds, whose slope matches −1/β₀ to 5 digits (§3).

Nothing here is proved. A proof would need the following.
- (i) A rigorous existence and enclosure of P₀ and β₀. No source opened for CCF gives one: 2201.06780 is numerical, and EF 2020 is numerical/asymptotic.
- (ii) Nonlinear stability of P₀ in a weighted norm strong enough to control the far field. This means finite-codimension stability, applied to this datum, as in the Chen–Hou–Huang Hou–Luo argument that CEF name.
- (iii) That the solution from 1/(1+x²) actually enters the stable regime. This is the "control of the dynamics approaching T" that CEF stress; a numerical profile alone does not give it.
- (iv) The step from convergence in the rescaled frame to uniform-in-x Hölder bounds for θ on ℝ, matching the frozen outer solution.

The extension to "every even datum with a non-degenerate maximum" is a further, classification-type conjecture. It is not supported by our runs, which use one datum per a.

### 3. "cusp exponent + dissipation threshold = 1" at other a

Each row lists:
- β₀(a), from the profile solver (N2048 and N4096 agree to <= 3e-15);
- 1 − 1/β₀ = 1 − s₀(a);
- β_dyn, from the time evolution of the CEF-type datum w₀ = −2x/(1+x²)² under gCLM at that a (closest approach, τ ≈ 32);
- the cusp exponent μ_evo, measured independently as 1 + the plateau of d log|Ω|/dξ in the far-field region the evolution has already built (ξ = 15–40, τ = 35). This is the Hölder exponent of θ = ∫w frozen at T.

| a | β₀(a) | 1 − 1/β₀ | β_dyn (from datum) | μ_evo (evolution far field) | μ_evo − (1 − 1/β₀) |
|---|---|---|---|---|---|
| −2 | 3.333990056639 | 0.700059 | 3.333990055 | 0.70006 | < 1e-5 |
| −1.5 | 2.758651076670 | 0.637504 | 2.758651074 | 0.63750 | < 1e-5 |
| −1 | 2.180777662900 | 0.541448 | 2.180777659 | 0.54145 | < 1e-5 |
| −0.75 | 1.890200912786 | 0.470956 | 1.890200907 | 0.47096 | < 1e-5 |
| −0.5 | 1.597711264044 | 0.374105 | 1.597711256 | 0.37410 | < 1e-5 |
| −0.25 | 1.301955832290 | 0.231925 | 1.301955822 | 0.23192 | < 1e-5 |
| 0 (CLM) | 1 (exact) | 0 | 1.0000000000 | log (θ ~ log\|x\|) | validation |
| 0.25 | 0.684513621251 | −0.461 | not run | θ unbounded at T | identity has no Hölder meaning |

Notes:
- **Plain statement.** The far-field exponent is not an independent quantity. Wherever the solution is asymptotically self-similar, the profile equation forces W ~ X^{−1/β} at large X, because HW → 0 and aU/X → 0 there, leaving βXW' ≈ −W. Scaling then makes the cusp exponent of θ exactly 1 − 1/β. The dissipation threshold s = 1/β is defined by the same scaling balance (sβ = 1). **So "cusp exponent + dissipation threshold = 1" is a scaling identity, a definition, not a testable law.** The table tests something else, and it passes:
  - the evolution from the CEF-type datum selects P₀ at every a < 0 tried (β_dyn = β₀ to about 1e-8);
  - the frozen far field it builds has the predicted exponent to 5 digits.
- **The identity is already in the literature.** Eggers–Fontelos 2020 eq. (14) state the matching condition θ ∝ ξ^{α(1+γ)/(1+α)} for their fractional family. At γ = 0, i.e. CCF, this is ν = α/(1+α) = 1 − 1/β. So "cusp exponent = 1 − 1/β" is collected (EF 2020), and adding "dissipation threshold = 1/β" is an algebraic rewriting.
- **a > 0.** Here β₀ < 1, so 1 − 1/β₀ < 0. The frozen w ~ |x|^{−1/β} is not integrable at 0, θ is unbounded at T, and the identity says nothing about Hölder thresholds.
- **a = −2.** μ = 0.70006 is not 7/10 (0.7000591 at 14-digit β₀). No pattern was found in μ(a).

### 4. Verdict on PDE-D2 (replaces its grade line; no edit to the text above)

- Keep the sharpened conjecture, with the wording "a conjecture sharpening CEF's §1.2 question". For θ₀ = 1/(1+x²), the threshold γ* equals 1 − 1/β₀(−1) = 0.54144798 (8 digits, 3 methods), with no ε loss and the endpoint included.
- Drop "cusp exponent + dissipation threshold = 1" as a separate law. It is a scaling identity, and its cusp half is in Eggers–Fontelos 2020 eq. (14).
- Novelty: the question and its window are CEF's (collected), and the cusp formula is EF 2020 (collected). What is new is the exact predicted value for CEF's datum, together with the numerical evidence that this datum's dynamics select P₀ (EF 2020 simulated 0.1 cos x on a period, not this datum). This is grade (4), a strengthening/sharpening of a posed question, down from (3).
- Corrected bound: 2/5 ≤ γ* ≤ 2/3.

CANDIDATE | PDE-D2 | conjecture sharpening CEF (2026) §1.2: for CCF from theta_0 = 1/(1+x^2), theta(t) bounded in C^alpha up to T iff alpha <= gamma* = 1 - 1/beta_0 = 0.54144798 (no epsilon loss) | grade: 4 | evidence: beta_0 = 2.18077766289985 (log grid N1024-8192, 14 digits), 2.1807776643 (rung solver), 2.1807776(6) (dynamic rescaling from this datum, 3e-9); far-field cusp from the evolution 0.54145; CEF proven 2/5 <= gamma* <= 2/3 | status: candidate (sharpening; "cusp + threshold = 1" withdrawn as a scaling identity, cusp formula collected from Eggers–Fontelos 2020 eq. (14))
