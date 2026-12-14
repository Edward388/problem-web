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
| prover | a student trained alongside | a gatekeeper: several provers, all must fail |
| criterion | barely provable (pass rate in (0, 1/4]) | true on the evidence + every tool fails + reaches widely |
| meaning, brevity | none | areas reached, existing conjectures implied or unified, statement length |
| output | used for training | stored by grade |

STP picks the exercises its own prover can barely solve; we pick conjectures that the evidence says are true, that
every known tool fails on, and that reach widely.

### Publishing format

Every survivor is a **candidate conjecture**, published with: a precise statement and its definitions, route and
starting point, evidence range, resistance record (tools, time, and an agent attack for the Top place), how to reproduce
the computation, breadth (areas reached, existing conjectures touched), grade. A Lean statement is included where the
objects exist in Mathlib (checked against small cases, and run through the provers); where we write a definition
ourselves it is marked "definitions are ours, not Mathlib; sanity checks included"; otherwise the page says
"Lean: not available (objects not in Mathlib)" with the reason. A
candidate later refuted is not deleted: its status becomes **refuted** and the counterexample is recorded.

## How candidates are kept

Great conjectures follow a power law. Most candidates will turn out minor; a few may shape a century, and no one can tell which at birth. So the engine works like a venture fund and an incubator: it keeps every candidate that clears the floor, sets aside a share of wildcards, and lets conjectures grow as they resist new tools and gain new connections.

The score never discards a candidate. A candidate is kept and published, whatever its score, when it clears the floor, which has four conditions:

1. its statement is precise: where the objects exist in Mathlib, the Lean statement elaborates and agrees with small cases;
2. it is not vacuous and not mistranslated: the hypotheses are satisfiable, the conclusion does not follow at once from them, and small cases agree with the computation;
3. it is new: not in the literature or in Formal Conjectures (a statement found there is listed as *collected*, with its source);
4. no elementary argument (parity, small factors, residues, a known theorem, a short induction) and no automatic tactic settles it at once.

Published candidates appear in three places:

1. **Top**: the highest by the birth-time score.
2. **Wildcards**: low score, but resistance that is unusually strong with no visible structural reason.
3. **Full store**: every candidate that cleared the floor, searchable and filterable by area, route, score and resistance record.

Candidates that do not clear the floor are not published, but they are kept in the record with the reason they failed. When a filter changes, they are taken out again and re-checked.

Every published candidate keeps a history: each later resistance attempt (tool, version, time, result), each new connection found, and whether it has been refuted. A refuted candidate is never deleted: its status becomes *refuted* and the counterexample is recorded. The grade is recomputed at each update, because big conjectures reveal themselves by surviving more than at birth.

The birth-time score uses only what can be seen when a candidate is new: statement length, the areas it links, the amount of evidence, a toolless signal (known methods fail for a structural reason), the route it came from, and the known theorems and patterns it unifies or explains. Signals that accumulate later (years open, fame, proposer, citations) are not used.

## How the engine is tested

Candidates may come from templates proposed by a language model or from mechanical search (data exploration, regression, pattern search, with no language-model proposal); the same filters apply to both. The engine's skill is measured only by mechanical rediscoveries and by the sealed test, and every result says *mechanical*, *model-proposed* or *not found*.

**Rediscovery test.** For each of 30 famous conjectures (21 with material the engine can compute, 9 without), the engine is given only the material that existed before the conjecture (for example point counts of elliptic curves, radicals of integers, prime data) and runs with its code frozen (tag `engine-freeze-blind1`). A hit counts only if a generic family written before the test was announced produced it. Result: **2 mechanical rediscoveries**, Goldbach's conjecture and Ramanujan's partition congruences. 13 more were found and 2 were similar, but only through templates written by a language model after the test was announced, so they are not counted. 4 were not found (Hasse bound, Ramanujan tau bound, Weil, Sato–Tate) and 9 had no material in the engine (BSD, Hodge, Navier–Stokes, Yang–Mills, P vs NP, Poincaré, Langlands, four colour, Hedetniemi).

**Sealed test.** A language model may remember famous conjectures, so a second test uses conjectures it cannot remember: posed after mid-2026 or little known. A separate agent chose them and sealed the statements; the engine received only the material (for example `sigma`, or `primes, cubes`), and its outputs were committed before the statements were opened.

First sealed set, 6 conjectures, frozen engine `engine-freeze-blind1`: **0 of 6 rediscovered**; 1 similar (a square-root bound for the least primitive root with a weaker constant, from a template, not counted). Four statement shapes were missing from the engine: relations between f(n+h) and f(n); sums of elements of two different sets; the distance from the terms of a sequence to a set; bounds that hold after a last exception. They have been added in general form, with no particular function or constant.

Second sealed set: 10 to 12 conjectures across number theory, combinatorics, graphs and polynomials, run on a newly frozen engine (`engine-freeze-blind2`); in progress. The first sealed set is kept as reference only and is not counted again.

## Problem Awards

**Problem Awards.** Awards ranging from US$1 up to US$1,000,000 are offered for new conjectures that prove to be problems of lasting depth. Each submission is assessed against the engine's criteria (evidence, novelty, and resistance to known methods), and whether an award is given, and its amount, is decided by the importance of the problem.

| Stage | Award |
|---|---|
| Clears the floor (new, true on the evidence, not vacuous, automatic tools fail) | US$1 – 1,000 |
| Resistance confirmed (all tools incl. public provers fail; reaches several areas) | up to US$10,000 |
| Stands (unsolved for years after publication; others begin to work on it) | up to US$100,000 |
| A major problem (recognised as shaping a field) | up to US$1,000,000 |

How awards are decided, in full: [AWARDS.md](https://github.com/Edward388/problem-web/blob/main/AWARDS.md). The Problem Awards are separate from the prizes of the open collaboration.

### How to submit

**How to submit.** Open an issue in the GitHub repository [Edward388/problem-web](https://github.com/Edward388/problem-web/issues/new?template=conjecture_submission.yml) using the "Conjecture submission" template, and state your new conjecture there. The issue's timestamp records that you posed it first. Each submission is assessed against the engine's criteria (evidence, novelty, and resistance to known methods), and accepted conjectures are published here under the submitter's name.

## Archive

[`archive/`](archive/) keeps the earlier open-problem web (graph data and list).

## Licence

Our files: Apache-2.0 ([`LICENSE`](LICENSE)). Collected material: see [`NOTICE`](NOTICE) and above.
