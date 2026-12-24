# The Anxiety of the AI Era: Problems That Never Run Out

If AI is the solver, we are the maker.
This is where we look for where the next century of mathematics will go.

This project collects the open conjectures mathematics already has, and builds an engine that discovers new ones: hard conjectures at the level of the next Millennium Problems. Each candidate is published with a precise statement, the evidence behind it, and the record of every tool that tried it; a Lean statement is included where the objects exist in Mathlib. In the spirit of Hilbert's 1900 list, its main job is to pose problems; where it can, it proves them too.

Mathematics is not the only source. Nature asks questions long before anyone writes them down, and some of the hardest problems in mathematics were first asked by physics. So the engine also reads across the sciences — from fluids and weather, quantum matter, statistical mechanics, chemical reaction networks and living populations to the limits of computation, and more — and turns what their models suggest into precise mathematical statements. The questions come from the world; the answers must come from proof.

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



## Archive

[`archive/`](archive/) keeps the earlier open-problem web (graph data and list).

## Licence

Our files: Apache-2.0 ([`LICENSE`](LICENSE)). Collected material: see [`NOTICE`](NOTICE) and above.
