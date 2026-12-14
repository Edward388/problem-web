<!-- Research note of the Conjecture Engine (window 6, attack/AG-D4_special.md), copied unchanged. Paths like ~/a6eng_py/... are the cluster working folders of the original runs; the scratchpad scripts it mentions are now in ../src (kl2.py, klideal.py, f1.py, f2s.py, f3.py, exact_check.py) and ../attack (klzga.c, att.py). -->

# Agent attack on AG-D4 (rule R1): special cases, analogues, "make it pushable"

Date 2026-12-13. One of 6 attack agents, about 2 hours. Brief: (a) the failure side for every m ≥ 7 at once;
(b) the LC side for (∞,∞,∞), Ã2, C̃2 from closed formulas; (c) analogues (R̃, rank function, G/P).
The engine poses questions and does not answer them. Below, "proved" means a complete argument from the cited
(opened) sources plus exact finite computation. Everything else is labelled as a claim or a conjecture.

Notation. W(a,b,c) is rank 3. The bad edge is I = {s,t} with label m. r is the third node. K = {i ∈ I : m(r,i) = 2},
so K = {s} when the triangle has a 2 ("r commutes with s") and K = ∅ when it has none. D_k^x is the alternating
word in s,t of length k that starts with x. Z_{u,v} = Σ_{y∈[u,v]} q^{ℓ(y)−ℓ(u)} P_{y,v}.

## 0. Summary

- **Proved (Lemma 1, all m, all other labels).** For y in X = W_I ∪ W_I r W_I (the elements with at most one r),
  the interval [e,y], the lengths and all KL polynomials P_{x,y} depend only on m and K. They do not depend on the
  labels m(r,i) ∈ {3,4,…,∞} for i ∉ K. So every one-r failure is independent of the two other labels.
- **Proved (reduction of the failure side of R1 to two one-parameter families).** Every irreducible rank-3
  triangle that violates R1 contains one of: F1(m) for some m ≥ 6 (with a 2), F2(m) for some m ≥ 8 (no 2), one of
  21 explicit triangles F3 (no 2, every finite label ≤ 7, some label 7), or H3. F3 and H3 are finite exact checks,
  done here.
- **Proved by exact computation:** F1(m) fails for 6 ≤ m ≤ 80, and F2(m) fails for 8 ≤ m ≤ 60. With Lemma 1 this
  proves: **every irreducible rank-3 Coxeter group that violates R1, with a "bad" finite label ≤ 80 (if it has a 2)
  or ≤ 60 (if not), has a Bruhat interval where Z is not log-concave. The other labels are arbitrary
  (any values in {3,…,∞}).** This is an infinite family of triangles, because the other labels are unbounded.
- **Not proved:** the uniform statement for all m (an m-stabilisation lemma, §3). The data are exactly stable,
  with closed forms (§3), so the gap is a single explicit lemma. Mark: **pushable**. The brief's proposed mechanism
  ("for ℓ(v) < m no braid move of length m occurs") is **wrong as stated** for the bad edge: the failing v has
  m+3 or more s,t-letters and uses the length-m relation. The correct locality is Lemma 1. It removes the *other*
  labels, not m.
- **New observations.** (i) In F1 the failing interval has P_{y,v} = 1 for every y in [u,v], so
  Z_{u,v} = the rank-generating function of [u,v] = 1,5,10,10,7,5,3,1, which is purely poset-theoretic. (ii) For F1
  also Z_{e,v} (u = e, the "IH Poincaré polynomial") fails: 1,3,5,7,10,13,14,…, with 7² < 5·10. (iii) Closed
  forms, conjectural for general m: P_{x,v} = 1 + q^4 if x ∈ W_I and x ≤ D_{m−5}^s, and P_{x,v} = 1 otherwise (§3).
- **(b)** Ã2: the Libedinsky–Patimo formula writes each P_{y,θ} as a sum of indicators of nested lower intervals, so
  Z is a sum of shifted rank-generating functions. LC then reduces to an explicit lattice-point computation, where
  the hard step is a sum of LC sequences (§4). Not done. (∞,∞,∞): Dyer's formula was not opened, so nothing is claimed.
- **(c)** The rank-generating function does **not** follow R1: it fails in C̃2, (2,3,∞), (3,3,4) and others
  (existing data). Brenti's R̃ (Q) version had **no failure at all** in a sample of 12 triangles that contains
  R1-good and R1-bad groups (about 4.4·10^6 pairs). So R1 is specific to the IC object Z. G/P: not done.

## 1. Lemma 1 (one-r locality): statement and proof

**Lemma 1.** Let (W,S) have rank 3, S = {s,t,r}, with I = {s,t}, m = m_st ∈ {2,…,∞} and
K = {i ∈ I : m(r,i) = 2}. Assume m(r,i) ≥ 3 for i ∈ I∖K. Let X = W_I ∪ W_I r W_I. Then X is a lower ideal of Bruhat
order. The poset X, the length function on X, left and right multiplication by s,t on X, and all P_{x,y} and
R_{x,y} (x,y ∈ X) are determined by (m, K) alone: they are the same for every choice of the labels m(r,i) ∈
{3,4,…,∞}, i ∉ K.

*Sources opened:* Billey–Konvalinka–Petersen–Slofstra–Tenner, "Parabolic double cosets in Coxeter groups",
arXiv:1612.00736 (PDF via pdftotext): Prop. 2.7, Cor. 2.8 (double parabolic decomposition), Lemma 2.9. Wikipedia
"Coxeter group" (?action=raw, 36.6 KB): the subword property of Bruhat order. Wikipedia "Kazhdan–Lusztig
polynomial" (?action=raw, 26.4 KB): the R-recursion (cases sx<x, sy<y; xs<x, ys<y; sx>x, sy<y) and the
inversion formula that determines P from R.

*Proof.* r ∈ ^I W^I (no left or right descent in I). By Cor. 2.8 with H = I ∩ rIr^{-1} = K (rsr = s ∈ S iff
m(r,s) = 2, and rtr ∉ S when m(r,t) ≥ 3), every element of W_I r W_I is uniquely u r v with u ∈ W_I^K (minimal
coset representatives of W_I/W_K) and v ∈ W_I, and ℓ(urv) = ℓ(u)+1+ℓ(v). W_I and W_I^K, as sets with length and
left and right multiplication by s,t, depend only on I2(m) and K. Left multiplication: i·(u r v): write iu = u′h
with u′ ∈ W_I^K, h ∈ W_K, so iurv = u′ r (hv), because h commutes with r. Right multiplication: urv·i = u r (vi).
Both maps are determined by (m,K). X is a lower ideal: by the subword property, an element below urv is a subword
of word(u) r word(v), so it has at most one r and lies in X. The Bruhat order on X is determined too. A subword
without r is a product u′v′ in W_I. A subword with r is u′ r v′, put in normal form as above. Each case is computed
in I2(m) with the rule h r = r h for h ∈ W_K (BKPST Lemma 2.9 gives the order inside the double coset). For R: every
y ∈ X other than e and r has a left or right descent in I (if y = urv with u ≠ e, a left descent of u; if u = e,
then v ≠ e and a right descent of v). So the Wikipedia R-recursion with a descent in I computes R_{x,y} (x,y ∈ X)
from R-values on X only, starting from R_{x,e} and R_{x,r}. P_{x,y} is then fixed by the inversion formula, whose
sum runs over [x,y] ⊆ X. ∎

Consequence: for one-r intervals (F1, F2) one may take the other labels to be ∞, or any value ≥ 3. This was
also checked numerically: F1, m = 6..13, b ∈ {3,…,8,12,20,∞}; F2, m = 8..12, (b,c) over 10 pairs that include 3,
7, 8, 20 and ∞. Every Z agrees exactly.

The brief's mechanism, for the record. "No braid move of length > ℓ(v) occurs in words of length ≤ ℓ(v)" is true
(Matsumoto, Wikipedia ?action=raw 2.4 KB, opened; it also needs Tits' reducedness criterion, which was **not**
opened). It gives: any label > ℓ(v) behaves as ∞. That is weaker than Lemma 1 and does not touch the bad label m,
because the failing v has more than m letters s,t. Lemma 1 makes it unnecessary for F1 and F2. F3 is computed
with the labels as given, ∞ included, with no truncation.

## 2. Reduction of the failure side and what is computed exactly

Every irreducible rank-3 triangle violating R1 is of one of these types.
- It has a 2 and a finite label m ≥ 6. The 2-edge is {r,s}, and both other edges share a vertex with it. Take
  I = the m-edge: then K is that shared vertex. Family **F1(m)** (m ≥ 6), with every third label b ∈ {3,…,∞}.
- It has no 2 and a finite label m ≥ 8: family **F2(m)**, K = ∅, any b, c ∈ {3,…,∞}.
- It has no 2, and every finite label is ≤ 7 with some label 7: one of the 21 triangles (b,c,7), b,c ∈ {3,…,7,∞}: **F3**.
- H3 = (2,3,5).

**F1(m)** (W(2,b,m), m(r,s) = 2): v = D_5^s r D_{m−2}^t (length m+4), u = D_{m−3}^s (length m−3), ℓ(u,v) = 7.
Exact result: Z_{u,v} = 1,5,10,10,7,5,3,1 for every 7 ≤ m ≤ 80 (m = 6: 1,4,9,10,7,5,3,1). It is non-LC at index 4
(49 < 50). Z = rank-generating function of [u,v] in every case.
**F2(m)** (W(b,c,m), b,c ≥ 3): v = D_6^s r D_{m−2}^s (length m+5), u = s, ℓ(u,v) = m+4. Exact result for every
8 ≤ m ≤ 60: Z_{s,v} starts 1,5,11,16,21,28,… and is non-LC at index 4 (21² = 441 < 16·28 = 448). Full form for
m ≥ 11: 1,5,11,16,21,28,34,36^{m−10},35,31,24,17,12,8,4,1 (m = 8: …,28,30,24,…; m = 9: …,34,31,…; m = 10: …,34,35,31,…).
**F3** (21 triangles): v = r D_6^s r D_6^s r (length 15), u = r D_5^s r (length 7). Every one of the 21 fails:
Z = 1,11,27,29,24,20,14,6,1 when b = 3, and 1,13,28,29,24,20,14,6,1 when b,c ≥ 4 (these agree with the
klzg.c table). H3: u = s1s3, v = 2132132132132 (1-based), Z = 1,3,5,9,13,14,14,12,8,5,3,1 (agrees with the table).

These words agree with the shapes in ag_rep_theory.md "D4" and the first-failure lengths m+4 / m+5 / 15 / 13.

*Method.* A new exact Python checker, independent of klzg.c (no floats, no hashing). An element is the
lexicographically minimal word in its braid-move class. A word is reduced iff no braid-equivalent word contains a
factor ii (Tits' criterion: standard, Björner–Brenti Thm 3.3.1, not opened here; the checker's agreement with the
klzg.c table on F1 at m = 7..12, F3 and H3 is an independent cross-check). [e,v] is built by deleting letters. KL
polynomials come from the standard left-descent recursion, and R̃ from its recursion. The run takes seconds per m.
The scripts were in the session scratchpad (klideal.py, kl2.py, indep.py, ext.py, f3.py). They are short. Rebuild
them from this description before any reuse.

**Theorem-shaped output (proved, exact).** Let W be an irreducible rank-3 Coxeter group that violates R1. Suppose
W has a 2 and a finite label in [6,80], or has no 2 and a finite label in [7,60]. Then W has a Bruhat interval
[u,v] with Z_{u,v} not log-concave: an explicit one from F1/F2/F3/H3, at ℓ(v) = m+4, m+5, 15 or 13. All other
labels are arbitrary in {3,…,∞}. (Proof: Lemma 1, the reduction above, and the exact computations.)

Parabolic inheritance (AG-D4+ "only if"): the same holds in every rank, for configurations whose bad label lies in
these ranges. Intervals and KL polynomials of a standard parabolic subgroup are those of W.

## 3. What remains for the uniform-in-m failure side (pushable)

**Stabilisation lemma (open; the one gap).** For every m ≥ 7, in W(2,∞,m) with v_m = D_5^s r D_{m−2}^t:
 (S1) P_{x,v_m} = 1 + q^4 if x ∈ W_I and x ≤ D_{m−5}^s, and P_{x,v_m} = 1 for every other x ≤ v_m;
 (S2) the rank sizes of [e,v_m] are 1,3,5,7,9,11,12^{m−5},10,7,5,3,1;
 (S3) the rank sizes of [D_{m−3}^s, v_m] are 1,5,10,10,7,5,3,1.
(S1) and (S2) were checked exactly for m = 9, 10 (S1 element by element) and through the Z-values for all m ≤ 80.
(S1) implies P ≡ 1 on [u,v] (every y ≥ u has length ≥ m−3 > m−5). With (S3), this gives Z_{u,v} = 1,5,10,10,7,5,3,1
for all m. (S1)+(S2) give Z_{e,v_m} = 1,3,5,7,10,13,14^{m−6},13,10,7,5,3,1, which is also non-LC (7² < 5·10).
- (S2), (S3) are poset statements about W_I ∪ W_I r W_I and follow from Lemma 2.9 of BKPST and the dihedral Bruhat
  order (two elements of each length 1..m−1). They are a finite case analysis in the lengths, uniform in m, and
  routine.
- (S1) is the real content: a KL computation in a one-parameter family. Route: induction m → m+1 on the R-recursion,
  restricted to X (Lemma 1), with the normal form u r v. Alternatively, show (S1) for x = D_{m−5}^s and
  x = D_{m−4}^s, then use P_{x,w} = P_{sx,w} for s ∈ D_L(w) together with monotonicity (the latter was not opened). The
  analogue for F2 has the same shape (closed form above).
- Grade effect: the failure side is a direct computation with no barrier. It confirms the toolless mark "pushable",
  and it is now one explicit lemma away from a theorem.

## 4. (b) LC side on Ã2, (∞,∞,∞), C̃2

- Ã2 (opened: Libedinsky–Patimo arXiv:2005.02647, intro and Thm 1). Beyond the wall,
  H_{θ(m,n)} = Σ_{i=0}^{min(m,n)} v^{2i} N_{θ(m−i,n−i)}, and on the wall H_{x_n} = N_{x_n} + vN_{x_{n−3}} (+ two
  correction terms for even n). Here N_x is the sum over the lower Bruhat ideal of x, with
  N_x = Σ_{y≤x} v^{ℓ(x)−ℓ(y)}H_y; this reading of N follows LP's notation section, and the definition was seen
  only in passing. So P_{y,θ(m,n)} = Σ_i q^i [y ≤ θ(m−i,n−i)], and
  Z_{u,θ(m,n)} = Σ_i q^{2i}·(shifted) RGF[u, θ(m−i,n−i)]: a sum of shifted rank-generating functions of nested
  intervals. LP describe the ideals ≤ θ(m,0) as triangles (hexagons in general) in the alcove picture. So the rank
  sizes are lattice-point counts by length level, piecewise quasi-polynomial in (m,n). **Where it gets hard:** (1) for
  u ≠ e, [u,θ] is an intersection of an upper and a lower region and needs the description of the upper set
  ≥ u; (2) a sum of shifted LC sequences need not be LC, so LC of Z needs the explicit counts, not just LC of each
  RGF (the existing data: rank-LC holds in Ã2, 0 failures). (3) Elements of the S3-orbits rθ, θs, rθs and the wall
  x_n need separate (finite-type) formulas. This is pushable but long. Not attempted beyond this reduction.
- (∞,∞,∞): Dyer's formula is only cited inside LP and Elias–Libedinsky. It was not opened, so nothing is claimed.
  Suggested first step: test whether every P_{y,w} there is also a sum of indicators of nested lower intervals, as in
  Ã2 (one script).
- C̃2: Batistelli–Bingham–Plaza (opened in round 1 by another agent, not reopened) cover only the big/thick
  regions. Here the rank function itself is *not* LC (120,963 intervals in the existing data), so the Ã2 strategy
  (Z = sum of RGFs, each LC) cannot work as stated for C̃2. The P-corrections must repair rank failures. This is the
  most interesting of the three: **C̃2 is a group where Z is LC (to ℓ ≤ 32) though the rank function is not.**

## 5. (c) Analogues

- Rank-generating function (Brenti Conj. 2.11): it fails in C̃2, (2,3,∞), (3,3,4), (4,4,4), (2,4,5) and others,
  all R1-good (ag_rep_theory.md table "Where log-concavity of Z fails"). It holds (0 failures) in Ã2 and (∞,∞,∞).
  So R1 does **not** govern the rank version. But on the F1 failures the two coincide (P ≡ 1 there), so the
  R1-bad groups fail both.
- R̃ / Q-polynomials (Brenti Conj. 2.4): new exact sample. For 12 triangles ((2,3,7), (2,3,8), (2,4,6), (2,3,6),
  (2,4,5), (2,4,4), (3,3,3), (3,3,7), (2,3,∞), (∞,∞,∞), (3,6,6), (2,6,6)), take all pairs x < y in the lower ideals
  of 25 random reduced words of length 13 (about 4.4·10^6 pairs): **0** Q-non-LC. R1-bad and R1-good groups behave
  alike, so R1 does not govern R̃ in this range (Gaetz's failure is in S_14, far longer).
- Parabolic G/P (parabolic KL polynomials): not done in this pass.
- Conclusion for (c): within the computed range R1 is specific to the IC polynomial Z. Its combinatorial shadows
  (rank RGF, R̃) follow different rules. This supports the novelty claim: R1 is not a rule about Bruhat
  combinatorics alone.

## 6. Verdict for the attack log

- AG-D4 failure side: **pushable**, now reduced to the stabilisation lemma (S1) (one KL closed form in a
  one-parameter family, plus a routine poset count). It is a theorem for bad labels ≤ 80 (with a 2) and ≤ 60
  (without), with all other labels arbitrary.
- AG-D4 LC side: not attacked beyond §4. C̃2 deserves attention, because Z is LC while the rank function is not.
- No proof of the conjecture's essential (LC) side, and no counterexample. Agent attack contribution: 1 agent,
  about 2 h, failed on the LC side.

Sources opened in this pass: arXiv:1612.00736 (BKPST, §2); arXiv:2005.02647 (Libedinsky–Patimo, intro and Thm 1);
Wikipedia "Matsumoto's theorem (group theory)", "Coxeter group", "Kazhdan–Lusztig polynomial" (?action=raw, sizes
above). Not opened, used only as labelled: Tits' word-problem criterion (Björner–Brenti Thm 3.3.1), Dyer's universal
formula, monotonicity of KL polynomials.
