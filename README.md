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
4. are new (a statement already in the literature or in Formal Conjectures goes to "collected" with its source),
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

## Refutations

If you find an error in a candidate, or a proof or counterexample that settles it, please tell us: open an issue on GitHub ([Edward388/problem-web](https://github.com/Edward388/problem-web/issues/new?template=refutation.yml), label `refutation`) or email yoonlee9302@gmail.com, with the candidate's name and your evidence (proof, counterexample, or reference). We check every submission; if it holds, the candidate moves to *Refuted and withdrawn* with your evidence.

Every confirmed refutation is recorded in *Refuted and withdrawn* under the name of the person who found it (or anonymously, if they ask).

Refutations are valuable to us. When a refutation is itself significant — when it has wide impact, reveals something new, or connects to another conjecture or area — we offer a modest honorarium. Whether and how much depends on the importance of the refutation. Awards for new conjectures are described under [Problem Awards](#problem-awards).

We expect most candidates here to fail — to be refuted, found in the literature, or settled by a short argument. Only a few should survive. That is how the list is meant to work.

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

Every published candidate keeps a history: each later resistance attempt (tool, version, time, result), each new connection found, and whether it has been refuted. A refuted candidate is never deleted: its status becomes *refuted* and the counterexample is recorded. Every candidate, clause or wording that is refuted, found in the literature, settled by a short argument, revised or regraded is listed under *Refuted and withdrawn* (date, cause, reason, evidence) and entered in the Log of the same update. The grade is recomputed at each update, because big conjectures reveal themselves by surviving more than at birth.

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
