# The Anxiety of the AI Era: Problems That Never Run Out

If AI is the solver, we are the maker.
This is where we look for where the next century of mathematics will go.

This project collects the open conjectures mathematics already has, and builds an engine that discovers new ones: hard conjectures at the level of the next Millennium Problems. Each candidate is published with a precise statement, the evidence behind it, and the record of every tool that tried it; a Lean statement is included where the objects exist in Mathlib. In the spirit of Hilbert's 1900 list, its job is to pose problems, not to solve them.

Problems are inexhaustible. Let AI solve them all. For every problem solved, the engine hands over the next.

## Collected

| collection | where | authors | licence |
|---|---|---|---|
| Formal Conjectures, commit `81d5b5b` (2,394 Lean files, 2,087 statement files) | [`collected/formal-conjectures/`](collected/formal-conjectures/) | The Formal Conjectures Authors: Google LLC and the contributors listed in [`AUTHORS`](collected/formal-conjectures/AUTHORS); upstream https://github.com/google-deepmind/formal-conjectures | Apache-2.0 (software), CC-BY 4.0 (other materials) |

Each collected statement keeps its upstream file and its upstream source URL (the original problem list or paper).
We do not rewrite these statements; the engine only compares against them and links to them. No file has been changed
(a changed file would carry a header line saying so and be listed in [`collected/CHANGED.md`](collected/CHANGED.md)).

Third-party material inside the collected files (per-file marks in [`collected/FC_LICENCES.tsv`](collected/FC_LICENCES.tsv)):

- **CC-BY-SA 4.0**: text from Wikipedia, MathOverflow and the OEIS (724 files cite at least one of them: Wikipedia
  265, MathOverflow 35, OEIS 476).
- **CC-BY 4.0**: material from bbchallenge.org (3 files) and the other non-software materials of Formal Conjectures.
- Apache-2.0: material from the Equational Theories Project (1 file).
- arXiv material: the licence of the paper named in the file (456 files cite arXiv).

## Conjecture Engine

The engine makes new candidate conjectures and keeps only those that

1. are true on the evidence (no counterexample in a large computed range),
2. resist every tool we have (automatic tactics and public provers neither prove nor refute them in a fixed time),
3. are not vacuous and not mistranslated (hypotheses satisfiable, conclusion not immediate from them),
4. are new (a statement already solved in the literature is dropped; one posed earlier and still open goes to Collected, credited to whoever posed it first),
5. reach widely (several areas of the chain, or several existing conjectures: implication, generalisation, unification).

Candidates come from three routes: **pattern** (mass computation over sequences, groups, polynomials, graphs, curves),
**analogy** (a theorem of one area moved to an area with similar definition structure) and **coincidence** (numbers or
structures from different places that agree).

### Prior work: STP

The engine is the structure of STP upgraded part by part: Kefan Dong and Tengyu Ma, *STP: Self-play LLM Theorem
Provers with Iterative Conjecturing and Proving*, Proceedings of the 42nd International Conference on Machine Learning
(ICML 2025), PMLR 267:14114–14136; arXiv:2502.00212.

| part | STP | Conjecture Engine |
|---|---|---|
| material | seed theorems | the whole chain + computed data + analogies between areas |
| conjecturer | variations of a seed | pattern, analogy, coincidence |
| evidence | none | counterexample search over a large range |
| prover | a student trained alongside | a gatekeeper: STP, Goedel-Prover-V3 and DaVinci-Prover-9B; all must fail (only where the statement stands in Mathlib) |
| criterion | barely provable (pass rate in (0, 1/4]) | true on the evidence + every tool fails + reaches widely |
| meaning, brevity | none | areas reached, existing conjectures implied or unified, statement length |
| output | used for training | stored by grade |

STP picks the exercises its own prover can barely solve; we pick conjectures that the evidence says are true, that
every known tool fails on, and that reach widely.

### Provers used as gatekeepers

Where a candidate's statement can be written with Mathlib definitions alone, three open-weight Lean 4 provers try to prove it and to prove its negation, one after another on one GPU. The candidate passes the prover gate only if all three fail. Where the objects are not in Mathlib, each prover is marked *not applicable*, which counts neither as a pass nor as a failure. The resistance record gives one line per prover: *failed*, *proved*, *disproved*, *version mismatch* (the statement does not elaborate in that prover's Lean version, so it was not tried) or *not applicable*.

| Prover | Source | Lean (training and verification) | Licence | Our setting |
|---|---|---|---|---|
| **STP** ([kfdong/STP_model_Lean_0320](https://huggingface.co/kfdong/STP_model_Lean_0320)) | Kefan Dong and Tengyu Ma, *STP: Self-play LLM Theorem Provers with Iterative Conjecturing and Proving*, ICML 2025; [arXiv:2502.00212](https://arxiv.org/abs/2502.00212) | Lean v4.9.0-rc1, Mathlib fork xinhjBrant/mathlib4 at `2f65ba7f` | MIT (model card) | whole-proof sampling, 64 samples for the statement and 64 for its negation, one GPU |
| **Goedel-Prover-V3** ([PrincetonPLI/Goedel-Prover-V3-FP8](https://huggingface.co/PrincetonPLI/Goedel-Prover-V3-FP8)) | Simon Park, Tomas Ortega, Rodrigo Porto, Jui-Hui Chung, Yoonsang Lee, Yikai Wu, Qishuo Yin, Ayush Khaitan, Alex Kontorovich, Sanjeev Arora, Danqi Chen and Liam Fowl, *Goedel-Prover-V3: A Frontier Lean Agent for Research-level Mathematics on a Single GPU*, 2026, [project page](https://princeton-pli.github.io/Goedel-Prover-V3) (the model card gives no arXiv number); agent interface from mini-Lean-agent, Ortega et al., [arXiv:2610.17331](https://arxiv.org/abs/2610.17331) | Lean v4.34.0, Mathlib v4.34.0 (`5ed29652`) | Apache-2.0 (model card) | FP8 weights, agent with one bash tool; 16 samples for the statement and 16 for its negation, at most 16 turns each, temperature 0.7; one H100 GPU (vLLM 0.19.0) |
| **DaVinci-Prover-9B** ([davinci-prover/davinci-prover-9B-midtrain-SFT](https://huggingface.co/davinci-prover/davinci-prover-9B-midtrain-SFT)) | model card (it cites no paper); its harness is described in Wenhong Zhu, Xuefeng Li, Jiashuo Zhang, Yu Chen, Tiantian Mi, Qipeng Guo and Pengfei Liu, *daVinci-Prover: Agent-Native Mid-Training for Formal Theorem Proving*, [arXiv:2611.16433](https://arxiv.org/abs/2611.16433) (linked from the harness README) | Lean 4.35.0, Mathlib `56a00585` | Apache-2.0 (model card); harness MIT | bf16 weights, the harness's tools without retrieval and Python; same samples and turns as Goedel-Prover-V3, temperature 1.0; the same GPU, after Goedel-Prover-V3 |

Smoke test (6 easy and 2 hard statements, 16 samples each): Goedel-Prover-V3 and DaVinci-Prover-9B each solved 5 of the 5 easy statements that elaborate in their Lean version, and neither hard one. STP on the 17 statements left by the first experiment: 2,176 attempts, none settled. Goedel-Prover-V3 and DaVinci-Prover-9B on the same 17: running (2026-12-14); results go into the Log. None of the 10 round-1 candidates can be stated with Mathlib alone, so for them every prover is *not applicable*.

### Publishing format

Every survivor is a **candidate conjecture**, published with: a precise statement and its definitions, route and
starting point, evidence range, resistance record (tools, time, and an agent attack for the Top place), how to reproduce
the computation, breadth (areas reached, existing conjectures touched), grade. A Lean statement is included where the
objects exist in Mathlib (checked against small cases, and run through the provers); where we write a definition
ourselves it is marked "definitions are ours, not Mathlib; sanity checks included"; otherwise the page says
"Lean: not available (objects not in Mathlib)" with the reason. A
candidate later refuted is not deleted: its status becomes **refuted** and the counterexample is recorded.

This list is updated continuously. Every candidate here, including the Top, can be removed at any time if it is refuted, already solved in the literature, settled by a short argument, or its statement fails. If a candidate turns out to have been posed before and is still open, it is not removed: it moves to Collected and is credited to whoever posed it first. Each removal, move or revision is listed under Refuted and withdrawn and dated in the Log.

### Collected open problems

Every problem on this page carries an origin label. **New**: first found or posed by the engine. **Sharpened**: a known problem made sharper or stronger; the page gives the original source and what we changed. **Collected**: a known open problem, credited to whoever posed it first. Top and Wildcards hold only New and Sharpened items. The problems below were posed by others; we met them during novelty checks and list them with their first source. They are not ours. The same list is on the /conjectures page.

| | Statement | First posed (source) | Status | Met during |
|---|---|---|---|---|
| C1 | "Let W be a Weyl group, and u, v ∈ W. Then [u, v] is rank log-concave." (Brenti's own H3 example shows the statement fails for non-Weyl finite groups; there the sequence is still unimodal.) | [F. Brenti, "Some open problems on Coxeter groups and unimodality", Proc. Symp. Pure Math., arXiv:2410.09897 (2024), Conjecture 2.11 ("I feel that the following holds").](https://arxiv.org/abs/2410.09897) | open as of 2410.09897 (verified for A_n, D_n n ≤ 5, B_n n ≤ 4, F4, dihedral). Gaetz 2608.13836 refutes Brenti's Conj. 2.4 (R-polynomials), not 2.11. | round 1 (AG-C1, AG-1G) and round 2 novelty checks |
| C2 | Rank-unimodality of full lower Bruhat intervals [e, w]: "Unimodality might be true for full intervals, i.e. J = ∅." (also: "Are the theorems true for general (non-crystallographic) Coxeter groups?") | [A. Björner, talk "On the shape of Bruhat intervals", Séminaire Lotharingien de Combinatoire 61, Curia, Sept. 2008, slides "Questions" 1–2 (joint paper: Björner–Ekedahl, Ann. of Math. 170 (2009), arXiv:math/0508022, which proves top-heaviness for crystallographic W and notes that unimodality fails for parabolic quotients, Stanton). First poser: uncertain (the slides are the earliest opened place; the remark is informal).](https://arxiv.org/abs/math/0508022) | open: no opened source settles it. Note: the H3 LC counterexample (C1) does not touch the unimodal form. | round 2 novelty check (unimodality of Z-polynomials) |
| C3 | Does there exist α < 1 such that f^w_{⌊α·ℓ(w)⌋} ≥ … ≥ f^w_{ℓ(w)} for all w ∈ W? | [Björner–Ekedahl, "On the shape of Bruhat intervals", Ann. of Math. 170 (2009) 799–817, arXiv:math/0508022, closing question of the paper (also slide question 3).](https://arxiv.org/abs/math/0508022) | open as of the 2008 slides / 2009 paper; no later source checked. | round 2 novelty check (unimodality of Z-polynomials) |
| C4 | For every matroid M all roots of Z_M(t) lie on the negative real axis (so Z_M is log-concave). | [Proudfoot–Xu–Young, "The Z-polynomial of a matroid", arXiv:1706.05575 (2017), Conjecture 5.1.](https://arxiv.org/abs/1706.05575) | open as of 1706.05575; later partial results (FMSV 2024 γ-positivity; Xie–Zhang arXiv:2609.07636, sparse paving). | round 2 starting point 1-C1 (matroid Z-polynomials) |
| C5 | Vol-Det Conjecture: for any alternating hyperbolic link K, vol(K) < 2π log det(K). | [Champanerkar–Kofman–Purcell, "Geometrically and diagrammatically maximal knots", arXiv:1411.7915 (v4 2018), Conjecture 1.10 (verified for alternating knots ≤ 16 crossings). First poser: CKP; whether an earlier CKP paper stated it first was not checked (uncertain).](https://arxiv.org/abs/1411.7915) | open as of 1411.7915; Burton arXiv:1704.02344 proves families. | round 2 starting point 3-D1 (knot volume and determinant) |
| C6 | For any hyperbolic knot K, vol(K) < 2π log rank(reduced Khovanov homology of K) (contains C5). | [Champanerkar–Kofman–Purcell, arXiv:1411.7915, Conjecture 1.14 (verified for non-alternating knots ≤ 15 crossings).](https://arxiv.org/abs/1411.7915) | open as of 1411.7915. | round 2 starting point 3-D1 |
| C7 | Characterize by excluded minors the class of (i) rank-4, (ii) ternary, (iii) GF(4)-representable Rayleigh matroids. | [Choe–Wagner, "Rayleigh matroids", arXiv:math/0307096 (Combin. Probab. Comput. 2006), §6 "Open Problems". (The same list's "Is every matroid of rank three Rayleigh?" is settled: Wagner 2005.)](https://arxiv.org/abs/math/0307096) | open as of math/0307096; our search (Kummer–Sert 2023 and others) found no classification. | round 2 starting point PR-1 (Rayleigh matroids) |
| C8 | Q5.1: conditions on 0 = d0 < … < d_{m−1} < r for the lattices (5.4) to be ‖·‖*_1-isospectral; Q5.2: ‖·‖*_1-isospectral lattices not of type (5.4)?; Q5.3: families of more than two? (equivalently: lens spaces p-isospectral for all p). | [Lauret–Miatello–Rossetti, "Spectra of lens spaces from 1-norm spectra of congruence lattices", arXiv:1311.7167 (IMRN 2016), Questions 5.1–5.3.](https://arxiv.org/abs/1311.7167) | open; Q5.1 has a sufficient condition (DeFord–Doyle arXiv:1404.2574, Thm 1, necessity open). | round 2 starting point DG-1 (isospectral lens spaces) |
| C9 | "Are Ehrhart-equivalent rational polytopes always GL_n(Z)-equidecomposable?" | [Haase–McAllister, "Quasi-period collapse and GL_n(Z)-scissors congruence in rational polytopes", arXiv:0709.4070 (Contemp. Math., 2008), Question 4.1.](https://arxiv.org/abs/0709.4070) | open in general: yes for d = 2 (cited by HM), Turner–Wu arXiv:1412.0196 give "a partial negative answer" for a narrower notion (abstract opened); Erbe–Haase–Santos: yes for lattice 3-polytopes. | round 2 theory route (DG-1b) |
| C10 | (N) Oda: is every smooth projective toric embedding arithmetically normal, i.e. is every smooth lattice polytope IDP? | [Attributed to T. Oda; earliest opened text: Oda, "Problems on Minkowski sums of convex lattice polytopes", Oberwolfach abstract 1997, arXiv:0812.1418, Problems 1–2 (general lattice polytopes; the smooth form is not stated there in these words). The smooth form "(N) (Oda)" is stated in Bruns, "The quest for counterexamples in toric geometry", arXiv:1110.1840, §1, and as "Conjecture 1.1 (Oda Conjecture)" in Higashitani–Ohsugi arXiv:1908.01415. Exact first place: uncertain.](https://arxiv.org/abs/0812.1418) | open in dimension ≥ 3 as of 1908.01415v2 (2019) and 1110.1840; Haase–Paffenholz: smooth reflexive polytopes normal up to dim 8 (polymake page). Hegedüs 2603.14227 does not claim it (abstract opened). | round 2 starting point CG-1 (toric geometry) |
| C11 | (Q) Bøgvad: is the ideal of every smooth projective toric variety (toric ideal of every smooth polytope) generated in degree 2? | [Attributed to R. Bøgvad by Bruns arXiv:1110.1840 §1 and Higashitani–Ohsugi arXiv:1908.01415 Conj. 1.2; Bøgvad's original: not opened (first place uncertain).](https://arxiv.org/abs/1110.1840) | open in dimension ≥ 3 as of 1908.01415v2 and 1110.1840. | round 2 starting point CG-1 |
| C12 | "Given a > 0 describe the set of polynomials F_m ∈ R[x] such that ŵ generated by (3) has only real negative zeros" (fixed m or all m). | [Karp–Vishnyakova, "Generalized f-Eulerian polynomials: zeros and hypergeometric representations with applications", arXiv:2509.13897 (Sept 2025), Open problem 1.](https://arxiv.org/abs/2509.13897) | open as of 2509.13897. Our AN-1r (a = −n lattice residual) is a separate store item, not this problem. | round 2 starting point AN-1 (real zeros of 3F2 polynomials) |
| C13 | Is P_G(−1) ≠ 0 (reduced Euler characteristic of the coset poset non-zero) for every finite group G? | [K. S. Brown, "The coset poset and probabilistic zeta function of a finite group", J. Algebra 225 (2000) 989–1012: could not open (publisher page refused access). Secondary opened: Shareshian–Woodroofe arXiv:1406.6067, §1.1 ("The question of whether P_G(−1) is nonzero for all (finite) G remains open"; they settle Brown's contractibility question). Patassini 2013 calls it Brown's conjecture.](https://arxiv.org/abs/1406.6067) | open as of 1406.6067; Guralnick–Shareshian–Woodroofe 2024 still open. | round 2 starting point GT-1 (our sign rule was refuted; the question stays) |
| C14 | size(MOD3^r_n) = 3n − 5 − [(n + r) ≡ 0 mod 3] for all n ≥ 3 and r. | [D. E. Knuth, TAOCP Vol. 4 Fascicle 6 (2015), solution to exercise 480: could not open (not available). Secondary opened: Kulikov–Pechenev–Slezkin, "SAT-based circuit local improvement", arXiv:2102.12579 (MFCS 2022), §1.1, eq. (2).](https://arxiv.org/abs/2102.12579) | upper bound proved for all n there; lower bound open as of 2102.12579. | round 2 starting point CC-1 (exact circuit sizes) |
| C15 | Prove without large-cardinal axioms (or disprove) that the period of 1 in the Laver table A_n tends to infinity. | [First poser uncertain (follows Laver's I3-based theorem and Dougherty–Jech's PRA result). Opened: Biane, "Laver tables and combinatorics", arXiv:1810.00548 (2018), Introduction ("a challenge for combinatorialists to find an elementary proof of this fact (or to disprove it...)").](https://arxiv.org/abs/1810.00548) | open as of 1810.00548; Qi arXiv:2501.06733 gives no such proof. | round 2 starting points ST-1 and E-1 (Laver tables) |
| C16 | "Can one characterize this probability distribution [the limiting frequencies of periods 2^k in Laver tables], or give a formula for it?" | [Biane, arXiv:1810.00548 (2018), end of §8.](https://arxiv.org/abs/1810.00548) | open as of 1810.00548. | round 2 starting point ST-1 |
| C17 | If G is a minor-closed class of graphs, then ω(G) > 32/27 iff G does not contain all generalised triangles. | [T. Perrett, "Chromatic roots and minor-closed families of graphs", arXiv:1603.08255 (SIAM J. Discrete Math. 2016), Conjecture 1.1.](https://arxiv.org/abs/1603.08255) | open as of 1603.08255; later sources not checked for this conjecture. | round 2 starting point MP-1 (chromatic roots) |
| C18 | Let K be a number field and φ ∈ K(x) of degree ≥ 2: how does #Per(φ_p, P¹(F_p))/(1 + N(p)) vary as N(p) → ∞? (open in particular for non-Chebyshev PCF φ). | [Bridy–Jones–Kelsey–Lodge, "Iterated monodromy groups of rational functions and periodic points over finite fields", arXiv:2107.10310 (v2 2022), Question 1.2 (as stated there; whether they first posed it is uncertain).](https://arxiv.org/abs/2107.10310) | open as of 2107.10310. | round 2 starting point 5-D1 (our hypothesis was refuted; the question stays) |
| C19 | "Which non-regular graphs of diameter at least 3 are Bonnet–Myers sharp?" | [Cushing–Stone, "A note on non-regular Bonnet–Myers sharp graphs", arXiv:2405.04703 (2024), Question 5.3.](https://arxiv.org/abs/2405.04703) | open as of 2405.04703 (abstract: "an open problem what the classification is"). | round 2 starting point DG-2 (Bonnet–Myers sharp graphs) |
| C20 | Existence of a discrete hierarchy of unstable self-similar CCF solutions with decreasing λ. | [Wang–Lai–Gómez-Serrano–Buckmaster, arXiv:2201.06780 (v3 2023), running text (informal "one could conjecture").](https://arxiv.org/abs/2201.06780) | open: Castro–Enciso–Fernández 2609.37232 §1.2 (Sept 2026) cite only numerical/asymptotic work on unstable CCF profiles. | withdrawn PDE-N1 wording (2026-12-13); base of the published PDE-N1 (Sharpened) |
| C21 | Narrow the gap 2/5 ≤ γ ≤ 2/3 for the Hölder threshold of CCF from θ0 = 1/(1+x²): find γ and small ε with boundedness in C^α for α ≤ γ − ε and divergence for β ≥ γ + ε. | [Castro–Enciso–Fernández, arXiv:2609.37232 (2026), §1.2.](https://arxiv.org/abs/2609.37232) | open as of 2609.37232. | base of the published PDE-D2 (Sharpened) |
| C22 | Silvestre–Vicol C^{1/2} conjecture (a priori C^{1/2} estimate / vanishing-viscosity limits for the CCF transport equation). | Silvestre–Vicol, "On a transport equation with nonlocal drift", Trans. AMS 368 (2016), §7: could not open. Secondary opened: 2609.37232 §1 ("neither proves nor disproves the C^{1/2} conjecture [21]"). Exact wording not confirmed. | open as of 2609.37232. | PDE-D2 novelty check |
| C23 | For each a ≤ 1 and fixed points f_a ∈ 𝔻 of R_a: f_{a1} ≥ f_{a2} for a1 ≤ a2 ≤ 1, and a continuous family a ↦ f_a exists (implies uniqueness of fixed points in 𝔻). | [Huang–Qin–Wang–Wei, "Self-similar finite-time blowups with smooth profiles of the generalized Constantin–Lax–Majda model", arXiv:2305.05895 (v5 2024), Conjecture 3.12 (and §5.4).](https://arxiv.org/abs/2305.05895) | open as of 2305.05895v5 (uniqueness proved only for a = 0, 1). | withdrawn PDE-N2 clause (2026-12-14) |

## Refutations

If you find an error in a candidate, or a proof or counterexample that settles it, please tell us: open an issue on GitHub ([Edward388/problem-web](https://github.com/Edward388/problem-web/issues/new?template=refutation.yml), label `refutation`) or email yoonlee9302@gmail.com, with the candidate's name and your evidence (proof, counterexample, or reference). We check every submission; if it holds, the candidate moves to *Refuted and withdrawn* with your evidence.

Every confirmed refutation is recorded in *Refuted and withdrawn* under the name of the person who found it (or anonymously, if they ask).

Refutations are valuable to us. When a refutation is itself significant — when it has wide impact, reveals something new, or connects to another conjecture or area — we offer a modest honorarium. Whether and how much depends on the importance of the refutation. Awards for new conjectures are described under [Problem Awards](#problem-awards).

We expect most candidates here to fail — to be refuted, found already solved in the literature, or settled by a short argument. Only a few should survive. That is how the list is meant to work.

## How candidates are kept

Great conjectures follow a power law. Most candidates will turn out minor; a few may shape a century, and no one can tell which at birth. So the engine works like a venture fund and an incubator: it keeps every candidate that clears the floor, sets aside a share of wildcards, and lets conjectures grow as they resist new tools and gain new connections.

Many candidates have no Lean statement because their objects are not yet in Mathlib; where Lean is not available, each candidate gives a precise statement, its definitions, and scripts that reproduce the evidence.

The score never discards a candidate. A candidate is kept and published, whatever its score, when it clears the floor, which has four conditions:

1. its statement is precise: where the objects exist in Mathlib, the Lean statement elaborates and agrees with small cases;
2. it is not vacuous and not mistranslated: the hypotheses are satisfiable, the conclusion does not follow at once from them, and small cases agree with the computation;
3. it is new: not in the literature or in Formal Conjectures (a statement found there is listed as *collected*, with its source);
4. no elementary argument (parity, small factors, residues, a known theorem, a short induction) and no automatic tactic settles it at once.

Every candidate in the Top place or among the Wildcards is of at least one of three kinds, marked on its page: **C** (connection: the same number, structure or law in objects of two fields not linked before, and the question why), **Q** (deep question: a known phenomenon or a vague question turned into a short, precise, strong statement) or **D** (discovery: a regularity first seen in computation or data, such as a classification, a boundary or an exact value, and the question why it holds). A candidate of none of these kinds is kept in the Full store only.

Published candidates appear in three places:

1. **Top**: the highest by the birth-time score.
2. **Wildcards**: low score, but resistance that is unusually strong with no visible structural reason.
3. **Full store**: every candidate that cleared the floor, searchable and filterable by area, route, score and resistance record.

Candidates that do not clear the floor are not published, but they are kept in the record with the reason they failed. When a filter changes, they are taken out again and re-checked.

Every published candidate keeps a history: each later resistance attempt (tool, version, time, result), each new connection found, and whether it has been refuted. A refuted candidate is never deleted: its status becomes *refuted* and the counterexample is recorded. Every candidate, clause or wording that is refuted, already solved in the literature, settled by a short argument, revised or regraded, or moved to Collected because it was posed earlier, is listed under *Refuted and withdrawn* (date, cause, reason, evidence) and entered in the Log of the same update. The grade is recomputed at each update, because big conjectures reveal themselves by surviving more than at birth.

The birth-time score uses only what can be seen when a candidate is new: statement length, the areas it links, the amount of evidence, a toolless signal (known methods fail for a structural reason), the route it came from, and the known theorems and patterns it unifies or explains. Signals that accumulate later (years open, fame, proposer, citations) are not used.

## How the engine is tested

Candidates may come from templates proposed by a language model or from mechanical search (data exploration, regression, pattern search, with no language-model proposal); the same filters apply to both. The engine's skill is measured only by mechanical rediscoveries and by the sealed test, and every result says *mechanical*, *model-proposed* or *not found*.

**Rediscovery test.** For each of 30 famous conjectures (21 with material the engine can compute, 9 without), the engine is given only the material that existed before the conjecture (for example point counts of elliptic curves, radicals of integers, prime data) and runs with its code frozen (tag `engine-freeze-blind1`). A hit counts only if a generic family written before the test was announced produced it. Result: **2 mechanical rediscoveries**, Goldbach's conjecture and Ramanujan's partition congruences. 13 more were found and 2 were similar, but only through templates written by a language model after the test was announced, so they are not counted. 4 were not found (Hasse bound, Ramanujan tau bound, Weil, Sato–Tate) and 9 had no material in the engine (BSD, Hodge, Navier–Stokes, Yang–Mills, P vs NP, Poincaré, Langlands, four colour, Hedetniemi).

**Sealed test.** A language model may remember famous conjectures, so a second test uses conjectures it cannot remember: posed after mid-2026 or little known. A separate agent chose them and sealed the statements; the engine received only the material (for example `sigma`, or `primes, cubes`), and its outputs were committed before the statements were opened.

First sealed set, 6 conjectures, frozen engine `engine-freeze-blind1`: **0 of 6 rediscovered**; 1 similar (a square-root bound for the least primitive root with a weaker constant, from a template, not counted). Four statement shapes were missing from the engine: relations between f(n+h) and f(n); sums of elements of two different sets; the distance from the terms of a sequence to a set; bounds that hold after a last exception. They have been added in general form, with no particular function or constant.

Second sealed set, 10 conjectures across number theory, combinatorics, graphs and polynomials, newly frozen engine `engine-freeze-blind2`: **1 of 10 rediscovered mechanically**, 0 similar, 9 not found. The one found is Chen's conjecture (2008) that the distribution of the longest increasing subsequence over permutations of size n is log-concave; a generic family that tests every permutation statistic for log-concavity produced it. Caveat: that family and its list of statistics were written after the test was announced, while the sealed set was being chosen without its statements being seen. Shapes still missing: values pairwise distinct, primitive prime divisors, sums of four elements from two sets, one sequence dividing another and its neighbours, invariants of extremal graphs, structure of all solutions under a move. The first sealed set is kept as reference only and is not counted again.

**First experiment.** One pass of the pipeline, no learning: 1,981 candidates generated (pattern 1,860, analogy 45, coincidence 76), grouped into 387 families; 330 passed the evidence check, 176 the non-vacuous check, 152 were not explained by known methods, 124 were new, 103 got a Lean statement, 84 survived the Lean gatekeeper (10 tactics and `plausible`). A hand review of the top candidates found most of them elementary (settled by parity, small prime factors or square avoidance) or of a known type. After an elementary-argument check was added to the floor, 17 remained, all small variants of Legendre- or Goldbach-type statements. **Verdict: the first experiment produced no candidate of the depth the engine looks for.** Its results are not published as candidates. The engine now works field by field, like a mathematician: frontier first, then a few deep candidates per field, with the mass pipeline used as an evidence tool. The 17 that remained were then given to the public prover STP (Lean v4.9.0-rc1), 64 samples each for the statement and for its negation, 2,176 attempts in all: it settled none of them.

**Log.** Dated entries, oldest first. Past entries are not edited; a later finding is entered as a correction under its own date.

**2026-12-13.** Rediscovery test on the frozen engine `engine-freeze-blind1`: 2 of 21 rediscovered mechanically (Goldbach, Ramanujan's partition congruences). First sealed set (6 conjectures), same engine: 0 of 6; four missing statement shapes recorded.

**2026-12-13.** Engine refrozen as `engine-freeze-blind2` with the four shapes in general form. Second sealed set (10 conjectures): 1 of 10 rediscovered mechanically (Chen's log-concavity conjecture), with the caveat stated above.

**2026-12-13.** First experiment run through the floor: 1,981 candidates, 387 families, 84 past the Lean gatekeeper; hand review: no candidate of the depth looked for. Floor strengthened: an elementary-argument check (parity, small prime factors, residues, known interval theorems, short induction) added for every candidate; 17 remained.

**2026-12-13.** STP on the 17: 2,176 attempts (64 samples, statement and negation), none succeeded.

**2026-12-13.** Bar for the Top place raised: after the floor and the provers, a candidate needs an explanation of why known methods fail (marked *barrier*, *pushable* or *new barrier*) and must survive an attack by 4–8 agents for a fixed time.

**2026-12-13.** Round 1 begun, field by field: analytic number theory, low-dimensional topology, algebraic geometry and representation theory, nonlinear PDE. Withdrawn or regraded during the round: the Coxeter-label candidate's two-sided "sharp boundary" wording was withdrawn (groups with labels 5 or 6 that stay log-concave were found) and it was rewritten one way; for PDE-D2 the general law "cusp exponent + dissipation threshold = 1" was withdrawn because scaling forces it (a definition, not a test; the cusp half is already in Eggers–Fontelos 2020), leaving only the value conjecture, regraded 3 → 4; PDE-N1 was found partly known (Wang–Lai–Gómez-Serrano–Buckmaster 2022) and regraded 1 → 3; the three number theory candidates were graded 3.

**2026-12-14.** AG-D4 agent attack: 6 agents, about 2 h each, failed (neither proved nor refuted). The attack refuted the first-failure-length clause (for rank-3 groups with no label 2 and m ≥ 13 the first failure is at length m+4, not m+5); the clause was removed from the statement and kept as an observation. The switch at m = 13 was explained by a finite computation (AG-D4s, grade 4) and folded into AG-D4.

**2026-12-14.** Round 1 grades (candidate registry): grade 1: 3 (AG-D4, AG-D4+, AG-D2); grade 2: 2 (PDE-N2, KNOT-C1); grade 3: 14; grade 4: 6. Published: Top 0 (AG-D4 and PDE-N2 under review), Wildcards 2, Full store 8. Lean statement available for 0 of the 10 published: their objects (Kazhdan–Lusztig polynomials, self-similar blow-up profiles, knot Floer invariants) are not in Mathlib, so the provers do not apply; each candidate instead publishes scripts that reproduce its evidence. Elementary-argument check on the 10: none settled; 4 partly settled (AG-D2: the converse direction is immediate, statement reduced to one direction; KNOT-C1: zero on quasi-alternating knots, essential case the thick part, definition of inj fixed; PDE-N2: vanishing-order clauses follow from the exponent clauses and were removed, a_c defined; PDE-D2: reduced to the convergence question that Castro–Enciso–Fernández leave open).

**2026-12-14.** Final novelty search for PDE-N2: partly known. Known, with sources: dβ0/da = 4 ln 2 − 4 at a = 0 (Elgindi–Jeong 2017, Remark 1.2), earlier listed here as a new check; vanishing-order profiles for a > 0 (Huang–Tong–Wang 2026). Two clauses were removed from the statement: the a > 0 clause (monotone and unbounded exponent map), which does not fit Huang–Tong–Wang's data, and the a < 0 oscillation clause (several smooth profiles), which may conflict with Conjecture 3.12 of Huang–Qin–Wang–Wei. What remains: the exponent map as the organising object, a = 0 as its boundary, k_max(a) < 2 with k_max(a) → 2 at the rate 2 − k_max(a) ≈ 4|a| log(1/|a|). PDE-N2 left the Top review; it stays in the Full store, statement under revision.

**2026-12-14.** Final novelty search for AG-D4, AG-D4+ and AG-C1: nothing found that states, tests, proves or refutes them. AG-D4 and AG-D4+: new (partial search). AG-C1: partly known (unimodality from hard Lefschetz; on rationally smooth v it is Brenti's open Conjecture 2.11), new for other v. Still blocked: Semantic Scholar keyword search (HTTP 429), Dyer's "Rank two detection of singularities of Schubert varieties" (closed access). AG-D4 moved to the Top place.

**2026-12-14.** Candidate kinds introduced (C connection, Q deep question, D discovery) and assigned to the round-1 candidates: of the 10 published, C 1 (KNOT-C1), Q 3 (PDE-N2, AG-D2, AG-C1), D 4 (AG-D4, AG-1G, PDE-N1, PDE-D1), none 2 (PDE-D2, KNOT-C2; Full store only). Novelty of the 10: new (partial search) 7, partly known 3; PDE-N1 and PDE-N2 started next to recent papers and KNOT-C2 strengthens a known bound, while AG-D4 came from a combination no one had paired.

**2026-12-14.** Correction to 2026-12-14 (deployed list): the round-1 candidates were labelled *mechanical*; their statements were written by field agents (language models) from computed data, so they are *model-proposed*. Their evidence is computed; no round-1 candidate counts toward the engine's measured skill.

**2026-12-14.** New section *Refuted and withdrawn* under the Full store, with a matching row on each candidate page; the list now states that any candidate, the Top included, can be removed at any time. Filled with the round-1 removals and revisions dated above: 13 entries (refuted by counterexample 2: the AG-1G sharp-boundary wording, the AG-D4 first-failure-length clause; found in the literature 4: PDE-N1, the PDE-D2 law (also a scaling identity), PDE-N2's dβ0/da value and its a > 0 clause; elementary argument 4: the rewritten parts of AG-D2, KNOT-C1, PDE-N2, PDE-D2; statement revised 1: PDE-N2's a < 0 clause; regraded 2: AG-D4s folded into AG-D4, PDE-N2 grade 1 → 2). From now on this section and the Log are updated in the same deployment.

**2026-12-14.** Theory route T on AG-D4: Brenti's Z replaced by the symmetric Kazhdan–Lusztig–Stanley Z-function (Proudfoot, [arXiv:1712.01250](https://arxiv.org/abs/1712.01250); intersection cohomology of Richardson varieties in Weyl type). At the ideal where Brenti's Z first fails, the symmetric Z is log-concave in all 251 failing rank-3 triangle groups without a label 2, and fails, at u = e, in the 57 with a label 2 and in H3. Added to the AG-D4 page as a related observation; AG-D4 stays in the Top place, novelty *new (partial search)*. The literal statement "the symmetric Z is log-concave on every interval of every Coxeter group" is false by the same data (u = e); its corrected form (u ≠ e, no H3 parabolic subgroup) is false too: a rank-4 counterexample shifts the G̃2 failure to u = s (both under *Refuted and withdrawn*). Only the rank-3 boundary for the symmetric Z-function remains under test. Starting points found already known or settled at the novelty check in the other groups: 1-D1 (settled by computation: μ ∈ {0,1} only for A3, B3, Ã2), PR-1 (Choe–Wagner 2006), PDE-1 (Bérard–Helffer 2016), PR-2, DG-2 (Cushing–Stone 2024), AGv-2 for M̄_{0,n} (Aluffi–Chen–Marcolli conjecture, proved by Bérczi–Kiem 2026), CG-1 (Oda's question), 3-D1 (Champanerkar–Kofman–Purcell, [arXiv:1411.7915](https://arxiv.org/abs/1411.7915), Conj. 1.14), 5-D1 (only c = 0, −2 deviate at first order), GT-1 (our sign rule refuted by A6). Refutations section added under the candidate list; each entry of *Refuted and withdrawn* now says who refuted it.

**2026-12-14.** Round 2 begun (all fields, boundary hunting, internet novelty check before any computation). Starting points dropped at the novelty check, logic and complexity group, no computation run: **LG-1** (finite-basis status of every 3-element groupoid): partly known: the question is an announced expert project (McNulty–Willard, *The Chautauqua Problem, Tarski's Finite Basis Problem, and residual bounds for 3-element algebras*, listed as in progress on [McNulty's publication page](https://people.math.sc.edu/mcnulty/pubs/index.html)); examples and tools are in Ježek (1985), Berman–Burris's [computer study of 3-element groupoids](https://www.math.uwaterloo.ca/~snburris/htdocs/gpd.html) and Drensky's [2026 survey](https://arxiv.org/abs/2602.18805). **ST-1** (first-row periods of Laver tables): known: the period-statistics question and the period = 2^popcount rule are in Biane, [arXiv:1810.00548](https://arxiv.org/abs/1810.00548); further rules in [OEIS A401963](https://oeis.org/A401963) and Qi, [arXiv:2501.06733](https://arxiv.org/abs/2501.06733). **MT-1** (first-order sentences on G(n, n^−α)): known: the boundary has a name, the *spectrum* of a sentence (Shelah–Spencer; Matushkin–Zhukovskii, [arXiv:1701.06517](https://arxiv.org/abs/1701.06517)). **CC-1** (exact circuit size of symmetric Boolean functions): known up to 5 inputs (Knuth) and out of reach beyond with SAT methods (Kulikov–Pechenev–Slezkin, [arXiv:2102.12579](https://arxiv.org/abs/2102.12579)). These four are kept on the engine's list of dropped starting points, checked first when later rounds choose theirs.

**2026-12-14.** Rule change: a candidate or starting point that turns out to have been posed before and is still open is no longer removed: it moves to *Collected* and is credited to whoever posed it first; only problems already solved go to the dropped list. Every problem now carries an origin label: *New* (first found or posed by the engine), *Sharpened* (a known problem made sharper or stronger; original source and what we changed) or *Collected* (a known open problem, with its first source). Top and Wildcards hold only New and Sharpened items; Collected has its own section inside the Full store. Published candidates: New 6, Sharpened 4, Collected 0 (Top and Wildcards: 3, all New). Collected open problems met during rounds 1 and 2: 23. Causes in *Refuted and withdrawn* re-examined: PDE-N1 (first wording) moved to Collected (posed earlier by Wang, Lai, Gómez-Serrano, Buckmaster, [arXiv:2201.06780](https://arxiv.org/abs/2201.06780)); PDE-N2 dβ0/da and the PDE-D2 cusp law: already solved in the literature; PDE-N2 a > 0 clause: refuted by published numerical data.

**2026-12-14.** Round 2, theory route on AG-D4: a Hodge-type test. The known Kähler package (hard Lefschetz and Hodge–Riemann relations, Elias–Williamson) holds on both sides of the AG-D4 boundary, so it cannot separate them; every failing interval has primitive dimensions that level off and rise again. Added to the AG-D4 page under *Why known methods fail* (barrier). Observation not found in the sources we opened: for finite Coxeter groups the symmetric Z-function is a Kazhdan–Lusztig structure constant, Zk_{u,v} = coefficient of b_{w0} in b_{w0u}·b_{v^{-1}} (checked exactly on all intervals of A3, B3, I2(6) and on samples of H3, A4); with Elias–Williamson relative hard Lefschetz ([arXiv:1607.03271](https://arxiv.org/abs/1607.03271), Cor. 1.4) it gives unimodality of Zk in every finite Coxeter group. In Weyl type it follows by combining Baine–Hone ([arXiv:2601.16937](https://arxiv.org/abs/2601.16937)) and Creedon–Mazorchuk ([arXiv:2510.05817](https://arxiv.org/abs/2510.05817), Prop. 1); neither states it. Settled by this argument, so not a candidate. Stored (grade 3–4, not published): unimodality of Brenti's Z for u ≠ e (contains the open rank-unimodality question for Bruhat intervals, Collected C1–C2), the 4-D1 correlation lead (a fixed-q case of the short-interval variance of the Möbius function, Keating–Rudnick [arXiv:1504.03444](https://arxiv.org/abs/1504.03444)), and the AN-1r residual region (real-rooted 3F2 polynomials not explained by known tools; Driver–Love 2001, Driver–Jordaan 2002 and Driver–Jordaan–Martínez-Finkelshtein 2007 not opened).

## Problem Awards

**Problem Awards.** Awards ranging from US$1 up to US$1,000,000 are offered for new conjectures that prove to be problems of lasting depth. Each submission is assessed against the engine's criteria (evidence, novelty, and resistance to known methods), and whether an award is given, and its amount, is decided by the importance of the problem.

| Stage | Award |
|---|---|
| Clears the floor (new, true on the evidence, not vacuous, automatic tools fail) | US$1 – 1,000 |
| Resistance confirmed (all tools incl. public provers fail; reaches several areas) | up to US$10,000 |
| Stands (unsolved for years after publication; others begin to work on it) | up to US$100,000 |
| A major problem (recognised as shaping a field) | up to US$1,000,000 |

How awards are decided, in full: [AWARDS.md](https://github.com/Edward388/problem-web/blob/main/AWARDS.md). The Problem Awards are separate from the prizes of the open collaboration. Refutations of candidates are welcome too: see [Refutations](#refutations).

### How to submit

**How to submit.** Open an issue in the GitHub repository [Edward388/problem-web](https://github.com/Edward388/problem-web/issues/new?template=conjecture_submission.yml) using the "Conjecture submission" template, and state your new conjecture there. The issue's timestamp records that you posed it first. Each submission is assessed against the engine's criteria (evidence, novelty, and resistance to known methods), and accepted conjectures are published here under the submitter's name.

## Archive

[`archive/`](archive/) keeps the earlier open-problem web (graph data and list).

## Licence

Our files: Apache-2.0 ([`LICENSE`](LICENSE)). Collected material: see [`NOTICE`](NOTICE) and above.
