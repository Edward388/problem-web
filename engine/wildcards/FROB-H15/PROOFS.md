# FROB-H15: proofs of the supporting results

This file belongs to the Wildcards candidate FROB-H15 (supersingular primes of abelian varieties over number fields: infinitely many if and only if some Chebotarev class contains a non-excluded element of the Galois image along which only $O(p)$ Frobenius polynomials are compatible). The conjecture itself is open in both directions and is not proved here. What follows are the results proved on the way, which fix its wording and its examples.

Status legend.

- **Proved (two AI agents).** Each item so marked was written by one AI agent and then checked by at least one other AI agent who wrote their own proof first, before reading the first one, and compared them step by step. Gaps found by the second agent are closed in the text below, and each closing step was itself read by two agents. Not peer reviewed by human mathematicians.
- **One-writer draft.** Written by one agent and not re-derived by a second. **Not claimed.** Listed in Section 9 so that nothing on the candidate page rests on it unawares.
- **Standard inputs** are theorems from the literature used without re-derivation; most sources were not reopened by the readers (Section 10 lists them, and says which were opened).

Date: 2026-12-23. Lean: not available (Mathlib lacks abelian varieties over number fields, their reductions, supersingularity and adelic Galois images).

Reproduce: the numerical checks quoted below are scripts in [engine/reproduce/FROB-H15](../../reproduce/FROB-H15/README.md) (each runs in under two seconds on a laptop, except the PARI/GP run of Section 7, which took a cluster job to $p \le 10^6$).

## Contents

1. Setting and definitions
2. Lemma 1 (cyclic blocks)
3. Proposition C1 (elliptic curves over Q): the non-excluded part of every Chebotarev class is Haar-null
4. Proposition C1g (every dimension): odd order is always excluded; what follows about measure
5. Theorem L15a: complex conjugation always has supersingular shape
6. Theorem L15b: complex conjugation is never p-adically obstructed
7. The example $E \times E'$ over $\mathbb{Q}(i)$: $\delta_c = 2$, $\mathrm{ssdim} = 4$, and the failure of base-change invariance
8. What these results do for the statement
9. One-writer drafts (not claimed)
10. Standard inputs not re-derived
11. Open parts

## 1. Setting and definitions

$A$ is an abelian variety of dimension $g$ over a number field $K$, $B = \mathrm{Res}_{K/\mathbb{Q}} A$, and $V_\ell(B) = \mathrm{Ind}_{G_K}^{G_\mathbb{Q}} V_\ell(A) = \bigoplus_{\sigma \in G_\mathbb{Q}/G_K} V_\sigma$, each block $V_\sigma \cong V_\ell(A)$. $\Gamma$ is the closure of the image of $G_\mathbb{Q}$ on $\prod_\ell V_\ell(B)$ (all $\ell$ at once), and $\nu$ the multiplier (the cyclotomic character). An element of $\Gamma$ need not be the Frobenius of an actual prime.

*Frobenius type.* Fix a finite Galois $L/\mathbb{Q}$ containing the Galois closure of $K$, the fields of definition of the endomorphisms of $A$, and the splitting field of the centre of the Mumford–Tate group of $B$. A type $\tau$ is a conjugacy class of $\mathrm{Gal}(L/\mathbb{Q})$ (with a prime $P \mid p$ of $K$, whose residue degree $f$ is the orbit length of the class on the blocks); $\Gamma_\tau$ is the part of $\Gamma$ over $\tau$. For $g \in \Gamma$ and a $g$-orbit $O$ of blocks write $V_O = \bigoplus_{\sigma \in O} V_\sigma$.

*Centre-reduced block polynomials.* Let $Z(\mathrm{End}^0_K(A)) = \prod_k F_k$ (fields, idempotents $e_k$), $d_k$ the rank of $e_k V_\ell(A)$ over $F_k \otimes \mathbb{Q}_\ell$. For $g \in \Gamma$ and a $g$-orbit $O$, $\chi_{F_k,O}(g)(T)$ is the $F_k$-reduced characteristic polynomial of $g$ on $e_k V_O$ (degree $d_k|O|$).

*Supersingular shape (definition introduced by the engine).* $B_{F,m}$ is the set of tuples $b = (b_0, \dots, b_{m/2})$ in $O_F$ with $b_0 = 1$ such that every root of $\sum_j b_j S^{m-2j}$, in every complex embedding of $F$, is a root of unity. An element $g \in \Gamma$ has supersingular shape if for some $g$-orbit $O$ and some tuples $b^{(k)} \in B_{F_k, d_k|O|}$,
$$\chi_{F_k,O}(g)(T) = \sum_j b^{(k)}_j\, \nu(g)^j\, T^{d_k|O|-2j} \quad\text{for every } k,$$
with the same tuples in every $\ell$-adic component. This is the cyclotomic shape that the Frobenius of a supersingular prime has for large $p$ (odd coefficients vanish, even ones are $p^j$ times bounded integers); the lemma that actual supersingular Frobenius elements have this shape is a one-writer draft (Section 9) and is not used below. $\Sigma_\tau \subset \Gamma_\tau$ is the set of elements of supersingular shape.

*Obstructed type.* $\tau$ is (congruence-)obstructed if $\Gamma_\tau \cap \Sigma_\tau = \emptyset$. By compactness this is detected modulo some integer $N$. $\tau$ is p-adically obstructed if the basic class of the Kottwitz set $B(G_{\mathbb{Q}_p}, \mu)$ at primes of type $\tau$ is not supersingular ($G$ the Mumford–Tate group of $B$, $\mu$ the Hodge cocharacter).

*Models and exclusion.* A model of $A/K$ is an abelian variety $A_0/K_0$ such that $A_0$ and $A$ become isogenous over a common finite extension. An element $\gamma \in \Gamma$ is excluded if for some model $(A_0, K_0)$ the $K_0$-type of $\gamma$ is obstructed (congruence or p-adic).

*Growth exponent and supersingular dimension.* $W_\tau(p)$ is the set of Weil $p^f$-polynomials that occur as characteristic polynomials of $g^f$ on a block $V_\sigma$ for some $g \in \Gamma_\tau$ with $\nu(g) = p$; $\delta_\tau = \lim \log \#W_\tau(p) / \log p$ over primes $p$ of type $\tau$ (counted in the rational prime $p$). $\mathrm{ssdim}(A_K) = 2 \min\{\delta_\tau : \tau \text{ of positive density, not obstructed}\}$. On the page this is condition (ii) of the statement: "only $O(p)$ compatible polynomials" means $\delta \le 1$, i.e. $\mathrm{ssdim} \le 2$ on some class.

## 2. Lemma 1 (cyclic blocks)

**Lemma 1.** Let $g \in \Gamma$, $O$ a $g$-orbit of blocks of length $f$, $\sigma \in O$. Then $g^f$ stabilises $V_\sigma$ and $\det(T - g \mid V_O) = \det(T^f - g^f \mid V_\sigma)$; the same holds for the $F_k$-reduced polynomials. For $g = \mathrm{Frob}_p$ and $O$ the orbit of a prime $P \mid p$, $g^f \mid V_\sigma$ is conjugate to $\mathrm{Frob}_P$ on $V_\ell(A)$.

*Proof.* In a basis adapted to $V_{\sigma}, gV_\sigma, \dots, g^{f-1}V_\sigma$, $g$ is a cyclic block matrix with blocks $X_1, \dots, X_f$ (each $X_i$ maps one block to the next). Over a commutative coefficient ring, $\det(T - g) = \det(T^f - X_f \cdots X_1)$ (expand along the cycle, or apply the block formula $\det\begin{pmatrix}P&Q\\U&W\end{pmatrix} = \det(PW - QU)$ for $UW = WU$ inductively), and $X_f \cdots X_1 = g^f|_{V_\sigma}$. The centre acts blockwise and commutes with $G_\mathbb{Q}$, so the identity holds over $F_k \otimes \mathbb{Q}_\ell$. The Frobenius statement is the description of the induced representation: the stabiliser of the block $\sigma$ is $\sigma G_K \sigma^{-1}$, and $\mathrm{Frob}_p^f$ lies in the decomposition group of $P$ there. $\square$

Status: proved (two AI agents; re-checked by hand by the second reader of Proposition C1, and its case $f = 2$ by both readers of L15a). Standard input: the induced-module description of $V_\ell(\mathrm{Res}\, A)$.

## 3. Proposition C1 (elliptic curves over Q)

**Proposition C1.** Let $E/\mathbb{Q}$ be an elliptic curve without CM, $\Gamma$ the closure of the image of $G_\mathbb{Q}$ in $GL_2(\hat{\mathbb{Z}})$.

(i) For every prime $\ell \ge 3$, every $\gamma \in \Gamma$ whose image mod $\ell$ has odd order is excluded, by the model $E$ over $K_0 = \mathbb{Q}(E[\ell])$.

(ii) (element level) For every type $\tau$ over $K_0$, $\Sigma_\tau$ has Haar measure 0 in $\Gamma_\tau$.

(iii) (type level) The set of non-excluded elements of every Chebotarev class has Haar measure 0.

So a wording of the conjecture asking for a positive-density set of non-excluded primes would predict finitely many supersingular primes for every non-CM $E/\mathbb{Q}$, against Elkies' theorem; the statement therefore asks for one non-excluded element (second companion on the candidate page). The non-excluded set is null but not empty: complex conjugation is never excluded (Section 5).

*Proof of (i).* $K_0/\mathbb{Q}$ is Galois, the centre of $\mathrm{End}^0_{K_0}(E)$ is $\mathbb{Q}$ ($d = 2$). Let $\bar\gamma$ be the image of $\gamma$ in $\mathrm{Gal}(K_0/\mathbb{Q})$, $f = \mathrm{ord}(\bar\gamma)$ (the order of $\gamma \bmod \ell$). $\bar\gamma$ acts on the blocks of $\mathrm{Res}_{K_0/\mathbb{Q}} E$ by left translation on $\mathrm{Gal}(K_0/\mathbb{Q})$, so every orbit has length $f$, and every $h \in \Gamma$ over the same $K_0$-type satisfies $h^f|_{V_\sigma} \in \rho(G_{K_0})$, hence $h^f \equiv I \bmod \ell$ in the $\ell$-component. By Lemma 1 the block polynomial is $T^{2f} - t\,T^f + \nu^f$ with $t = \mathrm{tr}(h^f)$. If $f$ is odd, $T^f$ has odd codegree, so supersingular shape forces $t = 0$ in every component; but $t_\ell \equiv 2 \bmod \ell$ and $\ell \ge 3$. So the $K_0$-type is obstructed and $\gamma$ is excluded. $\square$

*Proof of (ii).* If $f = 2m$ is even, supersingular shape forces $t = -b_m \nu^m$ with $b_m \in \{0, \pm1, \pm2\}$. So $\Sigma_\tau$ lies in the finite union of the zero sets of $P_b(x) = \mathrm{tr}(x_\ell^f) + b\,\det(x_\ell)^m$ in the $\ell$-component. $P_b$ is a non-zero polynomial on $M_2(\mathbb{Z}_\ell)$ (on diagonal matrices it is $x^f + y^f + b(xy)^m$), so its zero set is Haar-null in $\mathbb{Z}_\ell^4$. The projection of $\Gamma_\tau$ to the $\ell$-component is a coset of an open subgroup of $GL_2(\mathbb{Z}_\ell)$ (open image at one prime), and Haar measure pushes forward to a multiple of Haar measure there. With (i) (odd $f$: $\Sigma_\tau = \emptyset$), $\Sigma_\tau$ is null for every type. $\square$

*Proof of (iii).* By Serre's adelic open image theorem $\Gamma$ contains the kernel of reduction mod some $N$; on each coset of that kernel the components at primes $\ell \nmid N$ range independently over $GL_2(\mathbb{Z}_\ell)$. A Chebotarev class is an open subset, so it contains a coset of such a kernel (for a larger $N$). The set of elements whose image mod $\ell$ has even order for every $\ell$ in a finite set $S$ of primes $\nmid N$ has measure $\prod_{\ell \in S} q_\ell$, $q_\ell$ = share of even-order elements of $GL_2(\mathbb{F}_\ell)$. For $\ell \equiv 3 \bmod 4$ the odd-order elements of $\mathbb{F}_\ell^*$ form a subgroup of index 2, and the split semisimple elements with both eigenvalues in it have share about $1/8$, so $1 - q_\ell \ge c > 0$ for all such $\ell$; Dirichlet gives infinitely many, so $\prod q_\ell = 0$. By (i) every element of odd order mod some $\ell \ge 3$ is excluded. $\square$

What the two checks covered. The first agent wrote (i) and (iii); the second wrote (i) and (ii) from scratch before reading, agreed on (i) step by step (adding that all orbits have the same length), proved the element-level statement (ii) by a different route (open image at one prime), and re-derived the input of (iii) (the share $1 - q_\ell$, recomputed by brute force: 0.1875, 0.0938, 0.1562, 0.1875, 0.0938, 0.1875, 0.1562 at $\ell$ = 3, 5, 7, 11, 13, 19, 23). Numerical illustrations (not part of the proof): two implementations of $q_\ell$ agree exactly for $\ell \le 13$; for $y^2 = x^3 + x + 1$ and good $50 < p \le 20000$ the share of $p$ with $\mathrm{Frob}_p$ of even order mod each of 3, 5, 7, 11, 13 is 0.472 against $\prod q_\ell = 0.458$, and all 12 supersingular primes pass (script oppc_oddorder.py). Standard inputs: Serre's open image (adelic for (iii), one prime for (ii)), Dirichlet, Haar-nullity of zero sets of non-zero polynomials, Lemma 1.

## 4. Proposition C1g (every dimension)

Let $A/K$ have dimension $g$, $\ell > 2g$ a prime not dividing the level of $\mathrm{End}$, $K_0$ the Galois closure of $K(A[\ell])$ over $\mathbb{Q}$.

**(i) (odd order excludes; every $A$, every $g$).** If $\gamma \in \Gamma$ has image of odd order $f$ in $\mathrm{Gal}(K_0/\mathbb{Q})$, then $\gamma$ is excluded by the model $A$ over $K_0$.

*Proof.* As in C1(i): $\mathrm{Gal}(K_0/\mathbb{Q})$ acts regularly on the blocks of $\mathrm{Res}_{K_0/\mathbb{Q}} A$, so every orbit has length $f$, and every $h$ over the $K_0$-type has $h^f \equiv I \bmod \ell$ on each block. By Lemma 1 the coefficient of index $f$ of the $F_k$-reduced block polynomial is $-\mathrm{tr}_{F_k}(h^f) \equiv -d_k \bmod \lambda$, which is non-zero because $d_k \le 2g < \ell$; supersingular shape requires it to vanish ($f$ odd). $\square$

**(ii) (density; every $A$).** Let $K_1/\mathbb{Q}$ be finite Galois, containing $K$, such that the image $\Gamma_1$ of $G_{K_1}$ is the product of its $\ell$-adic images (Serre's independence theorem). Every open subset of $\Gamma_1$ contains an open set of excluded elements; hence every Chebotarev class meeting $\Gamma_1$ contains a positive density of excluded primes.

*Proof.* Choose one large $\ell$ outside the level of the open set and put the $\ell$-component in the level-$\ell$ kernel: the identity mod $\ell$ has order 1, so (i) applies; exclusion is decided at a finite level, so the excluded set is open. $\square$

**(iii) (measure).** For a coset $y\Gamma_1$ let $o_\ell(y)$ be the share of elements of odd order in $y\Gamma_1 \bmod \ell$, and $E(y)$ the set of elements of $y\Gamma_1$ of even order mod every $\ell > 2g$ outside the level.

- (iii-a) If $\sum_\ell o_\ell(y) = \infty$ (or some $o_\ell(y) = 1$), then $E(y)$ is Haar-null, hence so is the non-excluded part $N(y) \subset E(y)$.
- (iii-b) When every $o_\ell(y) < 1$: $E(y)$ is null if and only if $\sum_\ell o_\ell(y) = \infty$ (independence and the product criterion).
- (iii-c) The converse for $N(y)$ is **not** shown: other models, other levels and the p-adic condition may exclude elements of even order mod every $\ell$.
- Open image case: if $\mathrm{End}(A_{\bar K}) = \mathbb{Z}$ and the adelic image is open in $GSp_{2g}(\hat{\mathbb{Z}})$ (known for $g$ odd and $g = 2, 6$ by Serre), then $o_\ell(1)$ is bounded below by about $2^{-(g+1)}/(2^g g!)$ for $\ell \equiv 3 \bmod 4$ (regular elements of a split maximal torus with all coordinates in the odd-order subgroup), so the non-excluded part of $\Gamma_1$ is null.

**Blocked cosets.** Call $y\Gamma_1$ blocked if $o_\ell(y) = 0$ for all large $\ell$. Shown (sufficient conditions): (a) the block permutation of $y$ on $\mathrm{Res}_{K/\mathbb{Q}} A$ has even order (every element then has even order mod every $\ell$); (b) $A$ is a CM elliptic curve and $y$ acts on the CM field by its non-trivial automorphism (trace-0 elements mod odd $\ell$ never have odd order). Not shown: that every blocked coset is of type (a) or (b); that $N(y)$ has positive measure on a blocked coset; anything about cosets $y \ne 1$ of odd block order and trivial component image; CM of dimension $\ge 2$ with $y$ acting on the CM algebra by an automorphism of odd order.

What the two checks covered. (i), (ii): both agents' proofs agree (the second adds that every orbit has length $f$). (iii): the first draft said "null if and only if the sum diverges" and "the non-excluded mass sits only on cosets of even block order"; the second agent found both too strong; the corrected statements (iii-a), (iii-b), (iii-c) and the blocked-coset list above were re-written by a third agent and confirmed by a fourth, with blocked type (b) restricted to CM elliptic curves. Numerical illustration (not part of the proof; script r18_oddshare.py): Monte Carlo odd-order shares in $GSp_4(\mathbb{F}_\ell)$: 0.113, 0.056, 0.095, 0.114 at $\ell$ = 3, 5, 7, 11, each above the bound $1/64$. Standard inputs: Serre's independence theorem; Serre's open image for $g$ odd or $g = 2, 6$ (only for the open-image case); Dirichlet.

## 5. Theorem L15a: complex conjugation always has supersingular shape

**Theorem L15a.** For every abelian variety $A$ over every number field $K$ and every complex conjugation $c \in G_\mathbb{Q}$, $\rho(c)$ has supersingular shape, in every $\ell$-adic component with the same tuple. Hence the type of $c$ is never congruence-obstructed, for any model.

For elliptic curves and a fixed level $n$ this is Poonen's Theorem 6 (IMRN 1998), proved by the same choice of complex conjugation; L15a extends it to every dimension, to centre-reduced block polynomials and to the same tuple in every $\ell$-adic component.

*Proof.* $\nu(c) = -1$. The orbits of $c$ on $G_\mathbb{Q}/G_K$ have length 1 or 2; $\sigma G_K$ is fixed iff $\sigma^{-1} c \sigma \in G_K$, iff the embedding $\iota \circ \sigma|_K$ is real. Fix a centre field $F = F_k$, $e = e_k$, $d = d_k$.

*Orbit of length 2 (complex place).* $c$ swaps $V_\sigma$ and $V_{c\sigma}$ $F$-linearly and $c^2 = 1$, so on $eV_O$ it is $\begin{pmatrix}0&Y\\X&0\end{pmatrix}$ with $YX = 1$. By the block determinant (Lemma 1, $f = 2$), $\chi_{F,O}(\rho(c)) = \det(T^2 - YX) = (T^2 - 1)^d = \sum_j \binom{d}{j} \nu(c)^j T^{2d-2j}$. The tuple $\binom{d}{j}$ is that of $(S^2+1)^d$, whose roots $\pm i$ are roots of unity; it is rational, so the same in every component.

*Orbit of length 1 (real place).* $\rho(c)|_{V_\sigma}$ is the complex conjugation $c'$ of $G_K$ at that real place. By the comparison isomorphism $V_\ell(A) = H \otimes \mathbb{Q}_\ell$, $H = H_1(A(\mathbb{C}), \mathbb{Q})$, compatible with $\mathrm{End}_K(A)$, $c'$ acts as the topological involution $F_\infty$. $F_\infty$ is $F$-linear (endomorphisms over $K \subset \mathbb{R}$ commute with it), so $eH = H^+ \oplus H^-$ as $F$-spaces. $F_\infty$ is antiholomorphic: on $H_\mathbb{R}$ with complex structure $J$, $F_\infty J = -J F_\infty$, while $J$ commutes with $F \otimes \mathbb{R}$. So $J$ maps $H^+_\mathbb{R}$ isomorphically onto $H^-_\mathbb{R}$, $\dim_F H^+ = \dim_F H^- = d/2$ (in particular $d$ is even). Tensoring with $\mathbb{Q}_\ell$, on every factor of $F \otimes \mathbb{Q}_\ell$ the two eigenspaces have dimension $d/2$, so $\chi_F(\rho(c)) = (T^2 - 1)^{d/2}$, tuple of $(S^2+1)^{d/2}$, rational and independent of $\ell$.

In both cases every $c$-orbit works and one orbit serves all $k$. For a model $(A_0, K_0)$ the same argument applies to $\rho_{A_0}(c)$. $\square$

What the two checks covered. The first agent wrote the proof above from the statement and definitions only; the second wrote their own proof first and found it identical step by step (both cases). An older proof of the real-place case through isotropy for the polarisation was found to have a gap (for a CM centre field and $\ell$ split in $F/F^+$, isotropy does not give rank $d/2$ on each factor, nor independence of $\ell$); it is superseded by the argument above; the conclusion is unaffected. Standard inputs: Artin comparison compatible with $\mathrm{End}_K(A)$ and with complex conjugation at a real place; $F_\infty$ antiholomorphic; the induced-module description; $\nu(c) = -1$; the block determinant. No hypothesis on the Mumford–Tate group, CM or non-CM, or the field $K$ is used.

## 6. Theorem L15b: complex conjugation is never p-adically obstructed

**Theorem L15b.** For every polarised $A$ over every $K$ and every prime $p$ unramified in $L$ of the type of a complex conjugation, the basic class of $B(G_{\mathbb{Q}_p}, \mu)$ is supersingular (all slopes $1/2$). Hence the type of $c$ is never p-adically obstructed.

*Proof.* $V = H_1(B(\mathbb{C}), \mathbb{Q})$, $\psi$ a polarisation, $h$ the Hodge structure, $C = h(i)$, $G$ the Mumford–Tate group (inside $GSp(V, \psi)$, containing the central weight cocharacter $w$), $\nu_{\rm sim}$ the multiplier, $Z_0$ the connected centre, $T_1 = (Z_0 \cap \ker \nu_{\rm sim})^0$.

Step A ($Z_0/w$ is $\mathbb{R}$-anisotropic). $\nu_{\rm sim} \circ w$ is non-trivial, so $Z_0 = w(\mathbb{G}_m) \cdot T_1$ up to isogeny. $T_1(\mathbb{R})$ commutes with $C$ and preserves $\psi$, hence preserves the positive definite form $\psi(x, Cy)$ (Riemann relations); so $T_1(\mathbb{R})$ is compact and $T_1$ is $\mathbb{R}$-anisotropic.

Step B (all conjugates of $c$ act alike). For a $\mathbb{Q}$-torus, anisotropy over $\mathbb{R}$ means complex conjugation acts by $-1$ on its cocharacters; a conjugate $c' = \sigma c \sigma^{-1}$ acts by $\sigma(-1)\sigma^{-1} = -1$ too. On $\mathbb{Q}w$ every element acts trivially. So every conjugate of $c$ acts on $X_*(Z_0) \otimes \mathbb{Q} = \mathbb{Q}w \oplus X_*(T_1) \otimes \mathbb{Q}$ as $+1 \oplus -1$, and the same on $X_*(G^{ab}) \otimes \mathbb{Q}$ ($Z_0 \to G^{ab}$ is a Galois-equivariant isogeny).

Step C. $\mu \cdot c(\mu) = w$ (with the sign convention fixed), so $\mu_{ab} + c(\mu_{ab}) = w_{ab}$. The cocharacter relevant at $p$ is a Galois conjugate $\nu' = \sigma(\mu_{ab})$, and by Step B $\nu' + c'(\nu') = w_{ab}$ for every conjugate $c'$ of $c$ (apply $\sigma$ to the identity and use that $\sigma c \sigma^{-1}$ acts as $c$; equivalently, $\nu' + c'(\nu')$ is $c'$-fixed, hence $\lambda w$, and pairing with $\nu_{\rm sim}$ gives $\lambda = 1$).

Step D (Kottwitz). The Newton point of the basic class is central and equals the average of the image of $\mu$ in $X_*(G^{ab}) \otimes \mathbb{Q}$ over the Frobenius orbit. For $p$ of the type of $c$, Frobenius acts through a conjugate $c'$ of $c$; the orbit of $\nu'$ is $\{\nu', c'\nu'\}$ (or $\{\nu'\}$, and then $\nu' = w_{ab}/2$), with average $w_{ab}/2$. So the Newton point is $w/2$, which acts on $V$ by $1/2$: every slope is $1/2$. $\square$

What the checks covered. The first agent's proof had a gap: it treated $\mathrm{Frob}_p$ as $c$ itself and the cocharacter at $p$ as $\mu$ itself. A second agent wrote their own proof first and closed the gap (Steps A–C); a third agent proved the closing step independently (own proof first) and confirmed it. So every step has two readers. For the example of Section 7 the closing step is vacuous: under hypothesis (H) there, $\mathrm{End}^0(B_{\bar{\mathbb{Q}}}) = \mathbb{Q}^4$, so $Z_0 = w(\mathbb{G}_m)$ and $\mu_{ab} = w_{ab}/2$ at every type. Numerical consistency on known CM cases (not part of the proof; script r17_l15b_check.py): $y^2 = x^3 - x$ and $y^2 = x^3 + 1$ supersingular at every inert and at no split $5 \le p < 3000$ (427 primes each, 0 violations); $y^2 = x^5 + 1$ of p-rank 0 at every $p \equiv 4 \bmod 5$ (104 primes) and ordinary at every $p \equiv 1 \bmod 5$ below 3000. Standard inputs: Kottwitz's description of the basic class of $B(G, \mu)$ and its Newton point ($G_{\mathbb{Q}_p}$ unramified for $p$ unramified in $L$, up to finitely many $p$); Riemann positivity; $\mathrm{MT}(V) \subset GSp(V, \psi)$ containing $w$; a torus with compact real points is $\mathbb{R}$-anisotropic; $Z_0 \to G^{ab}$ an isogeny.

## 7. The example $E \times E'$ over $\mathbb{Q}(i)$

$K = \mathbb{Q}(i)$, $A = E \times E'$ with $E, E'$ elliptic curves over $K$, both with full $K$-rational 2-torsion, satisfying

**(H)** $E, E'$ have no CM, and the four curves $E, E^c, E', E'^c$ ($c$ acting on coefficients) are pairwise not isogenous over $\bar K$ (equivalently: $E$ and $E'$ are not $\mathbb{Q}$-curves, and $E'$ is isogenous neither to $E$ nor to $E^c$).

The explicit pair used on the candidate page: $E: y^2 = (x+4+8i)(x-4-7i)(x-i)$, $E': y^2 = (x+5+3i)(x+5i)(x-5-8i)$. (H) holds for it: $j(E), j(E')$ are not real (a CM $j$-invariant in $\mathbb{Q}(i)$ would be rational, since class number $\le 2$ forces it to be real), so no CM; at $p = 53$ (split in $K$), $(a_P, a_{\bar P}) = (-10, -2)$ for $E$ and $(10, -6)$ for $E'$; since isogenous non-CM curves have $|a_P|$ equal at every good $P$ and $a_P(E^c) = a_{\bar P}(E)$, these four numbers certify all four non-isogenies. Two independent implementations (scripts r17_delta_c_check.py and r17_delta_c_second_reader.py) give the same values.

### 7.1 Every degree-1 type is obstructed

For $p \equiv 1 \bmod 4$, an element over a degree-1 type is, in the 2-adic component, $M = I + 2X$ on each curve ($E[2]$ rational) with $\nu \equiv 1 \bmod 4$. Then $\det M = 1 + 2\,\mathrm{tr} X + 4 \det X$, so $\mathrm{tr} M = 2 + 2\,\mathrm{tr} X = 1 + \nu - 4\det X \equiv 2 \bmod 4$. Supersingular shape (centre $\mathbb{Q} \times \mathbb{Q}$, $d = 2$, $|O| = 1$) requires trace 0 on each factor. So no element has supersingular shape. (For actual primes this is Walji's observation: $4 \mid \#E(\mathbb{F}_p) = p + 1 - a_P$ and $p + 1 \equiv 2 \bmod 4$, so $a_P \equiv 2 \bmod 4$, never 0; computed: $a_P \equiv a'_P \equiv 2 \bmod 4$ at all 78,336 degree-1 primes with $p \le 10^6$.) Status: proved (two AI agents, and re-derived in two further readings).

### 7.2 $\delta = 2$ at every degree-2 type

**Theorem.** Under (H), $\delta_\tau = 2$ for every type $\tau$ of primes $p \equiv 3 \bmod 4$ ($P = p\mathbb{Z}[i]$, $f = 2$).

*Proof.* Upper bound: $\mathrm{End}_K(A)$ contains the two idempotents, so every element of $W_\tau(p)$ is $(T^2 - aT + p^2)(T^2 - a'T + p^2)$ with integers $|a|, |a'| \le 2p$ (Hasse over $\mathbb{F}_{p^2}$): $\#W_\tau(p) \le (4p+1)^2$.

Algebra of the coset: fix $g_0$ in the non-trivial coset of $G_K$; every $g = g_0 k$ ($k \in \Gamma_K$) has $g^2 = (g_0 k g_0^{-1})\, g_0^2\, k$, and on $V(E)$: $g^2|_{V(E)} = s \cdot k_{E^c} \cdot k_E$ with $s = g_0^2|_{V(E)}$ fixed and $k_{E^c}$ the action on $V(E^c)$ transported; likewise for $E'$.

Lower bound at $\ell \nmid N$: by the adelic open image for the four curves (input [Prod] below), for all $\ell$ outside a finite set the $\ell$-component of the image of $G_K$ is the full fibre product $\{(x, y, x', y') \in GL_2(\mathbb{Z}_\ell)^4 : \text{equal determinants}\}$. Given any $(a, a') \in \mathbb{Z}_\ell^2$, choose $x, x'$ freely with the right determinant and put $y = x^{-1} s^{-1} C(a)$, $y' = x'^{-1} s'^{-1} C(a')$, $C(t)$ the companion matrix of $T^2 - tT + p^2$; determinants match because $\det s \cdot (\det x)^2 = p^2$ for the true Frobenius. So every pair is attained at such $\ell$.

Lower bound at $\ell \mid N$, uniformly in $p$: the set $R_\ell(p)$ of attained pairs is open (perturb $g$ by $u \in$ a principal congruence subgroup with multiplier 1; the trace map $X \mapsto \mathrm{tr}(MX)$ on $\mathfrak{sl}_2$ is non-zero unless $M$ is scalar, and the scalar case is avoided by a fixed perturbation; Hensel on the two independent blocks) and compact, hence a finite union of cosets of $\ell^{m(p)}\mathbb{Z}_\ell^2$. Central scalars $\lambda \in 1 + \ell^n\mathbb{Z}_\ell$ give $R_\ell(\lambda^2 p) = \lambda^2 R_\ell(p)$, and the multipliers fall into finitely many classes mod $(1 + \ell^n\mathbb{Z}_\ell)^2$, so $m_\ell = \max_p m(p)$ is finite. Jointly over $\ell \mid N$ the attained set contains a coset of $M\hat{\mathbb{Z}}^2$, $M = \prod_{\ell \mid N} \ell^{m_\ell}$, non-empty for every $p$ of type $\tau$ (a true Frobenius gives a point). Hence $\#W_\tau(p) \ge (4p/M - 1)^2$, and $\delta_\tau = 2$. $\square$

(H) is exactly what is needed: if $E' \sim E^c$ (or $E' \sim E$), then $\rho_{E'} = \rho_{E^c} \otimes \varepsilon$ with $\varepsilon^2 = 1$ and $a' = \pm a$ on the whole coset, so $\delta = 1$. In particular $E \times E^c$ over $\mathbb{Q}(i)$ has $\mathrm{ssdim} = 2$.

What the two checks covered. Two agents derived $\delta = 2$ independently (the second wrote their own derivation before reading the first) and agree on every step; the second confirmed that (H) is necessary and sufficient given non-CM, recomputed the certificates with a different implementation, and found one side claim (that a $\mathbb{Q}$-curve factor contributes $1/2$) to be only a sketch; that claim is not used here.

### 7.3 $\mathrm{ssdim}(A_K) = 4$

The positive-density types over $\mathbb{Q}(i)$ are degree 1 ($p \equiv 1 \bmod 4$) and degree 2 ($p \equiv 3 \bmod 4$). By 7.1 every degree-1 type is obstructed; by 7.2 every degree-2 type has $\delta = 2$; so $\mathrm{ssdim} \ge 4$. The type of complex conjugation is a degree-2 type, not congruence-obstructed (Theorem L15a) and not p-adically obstructed (Theorem L15b; here vacuous, since $Z_0 = w(\mathbb{G}_m)$ under (H)); so $\mathrm{ssdim} \le 2\delta = 4$. Hence $\mathrm{ssdim}(A_K) = 4$: along every class at least about $p^2$ polynomials are compatible, and the statement predicts finitely many supersingular primes for $A$ over $\mathbb{Q}(i)$ (a prediction, not a theorem; Section 11). Status: proved (two AI agents per ingredient, and the assembly read by two agents).

### 7.4 Base-change invariance fails; the clause on models is needed

Let $K' = K(\sqrt{1+2i})$, $v = (1+2i)$, $\bar v = (1-2i)$, $F = K(E[\infty], E'[\infty])$.

**Lemma (supersingular sets agree).** For every finite $K''/K$, the primes of $K$ and of $K''$ at which $A$ has supersingular reduction lie over the same rational primes, up to finitely many. *Proof.* At a prime $P'$ of $K''$ over a good prime $P$ of $K$, $A \bmod P'$ is the base change of $A \bmod P$ to a finite extension of the residue field, and supersingularity is a geometric property. Good reduction at $P'$ and at $P$ agree except at the finitely many primes ramified in $K''/K$ or of bad reduction. $\square$

**Theorem (linear disjointness).** For the explicit pair above, $K'$ is linearly disjoint from $F$ over $K$.

*Proof.* Let $F_5 = K(E[5^\infty], E'[5^\infty])$, $G_5 = \mathrm{Gal}(F_5/K)$, $F'$ the compositum of the $\ell$-division towers for $\ell \ne 5$, $G' = \mathrm{Gal}(F'/K)$.

Step 1 ($G_5 \supseteq SL_2(\mathbb{Z}_5)^2$). Each mod-5 image contains $SL_2(\mathbb{F}_5)$ by Serre's criterion (elements with $u = a_P^2/p \equiv 3 \bmod 5$ and with $a_P^2 - 4p$ a non-zero square and a non-square mod 5 occur: computed input L2). $H = G_5 \cap SL_2(\mathbb{Z}_5)^2$ projects onto $SL_2(\mathbb{Z}_5)$ on each side (commutators, and Serre's lemma for $\ell = 5$). If $H$ were a proper fibre product (Goursat), every non-trivial quotient of $SL_2(\mathbb{Z}_5)$ maps onto $A_5 = PSL_2(\mathbb{F}_5)$, so the projective mod-5 images would be identified by some $\alpha \in \mathrm{Aut}(A_5) = PGL_2(\mathbb{F}_5)$; as $G_5$ normalises $H$, $u(g_1) \equiv u(g_2) \bmod 5$ for every $(g_1, g_2) \in G_5$. But $u(E) \not\equiv u(E') \bmod 5$ at 49,509 of 78,336 degree-1 primes. So $SL_2(\mathbb{Z}_5)^2 \subseteq G_5$, and $G_5 = \{(a, b) : \det a = \det b\}$ with $G_5/SL_2(\mathbb{Z}_5)^2 = \mathbb{Z}_5^*$ (fixed field $K(\zeta_{5^\infty})$; $K \cap \mathbb{Q}(\zeta_{5^\infty}) = \mathbb{Q}$).

Step 2 (no $A_5$ in $G'$). For $\ell = 2, 3$, $GL_2(\mathbb{F}_\ell)$ is solvable and the kernel of reduction is pro-$\ell$. For $\ell \ge 7$: $\ell$ is unramified in $K$ and both curves are good or multiplicative at every prime above $\ell$ (computed input L1: every odd prime of bad reduction is multiplicative), so by Serre–Raynaud (and the Tate curve) the projective image of inertia contains a cyclic group of order $\ell - 1 \ge 6$ or $\ell + 1 \ge 8$, impossible in $A_5$; by Dickson every other subgroup of $PGL_2(\mathbb{F}_\ell)$ has composition factors $PSL_2(\mathbb{F}_\ell)$ ($\ne A_5$ for $\ell \ne 5$) or cyclic ones. A finite continuous quotient of $G'$ factors through finitely many $\ell$, so no finite quotient of $G'$ has $A_5$ as a composition factor.

Step 3 (no entanglement). Let $S = SL_2(\mathbb{Z}_5)^2$ and $L_0 = F_5 \cap F'$; $\mathrm{Gal}(L_0/K)$ is a common quotient of $G_5$ and $G'$. (a) Every non-trivial continuous quotient $Q$ of $S$ has a finite quotient with $A_5$ as a composition factor: $Q$ is perfect ($S$ is); the image $R$ of the pro-5 kernel $\ker(S \to SL_2(\mathbb{F}_5)^2)$ is a normal pro-5 subgroup; $Q/R \ne 1$ (a non-trivial perfect pro-5 group cannot exist, since a non-trivial pro-$p$ group has a non-trivial abelian quotient); $Q/R$ is a finite perfect quotient of $SL_2(\mathbb{F}_5)^2$, whose composition factors are among $\mathbb{Z}/2, A_5, \mathbb{Z}/2, A_5$, and it cannot be solvable, so $A_5$ occurs. (b) If $Y$ is a closed normal subgroup of a profinite group $X$ and $Y$ has a finite quotient with factor $A_5$, so does $X$: take an open normal $U$ of $X$ with $U \cap Y$ inside the kernel; $YU/U$ is a normal subgroup of $X/U$ mapping onto that quotient, and a composition series of $X/U$ through $YU/U$ contains $A_5$ (normality is needed). (c) The image $Y$ of $S$ in $\mathrm{Gal}(L_0/K)$ is closed and normal; if $Y \ne 1$, (a) and (b) give an $A_5$ factor in a finite quotient of $G'$, against Step 2. So $Y = 1$ and $L_0 \subseteq K(\zeta_{5^\infty})$. $F'$ is unramified at $v$ (Néron–Ogg–Shafarevich: both curves are good at $v$, computed input L1), while $K(\zeta_{5^\infty})/K$ is totally ramified at $v$ ($K_v = \mathbb{Q}_5$). So $L_0 = K$ and $\mathrm{Gal}(F/K) = G_5 \times G'$.

Step 4 (quadratic characters). Every quadratic character of $G_5 \times G'$ is $\psi_5 \psi'$ with $\psi_5 \in \{1, \chi_5\}$ ($G_5^{ab} = \mathbb{Z}_5^*$; $\chi_5$ belongs to $K(\sqrt 5)$, ramified at both $v$ and $\bar v$, computed input L4) and $\psi'$ unramified at $v$ and $\bar v$. So every quadratic subfield of $F$ is ramified at both of $v, \bar v$ or at neither. $K'/K$ is ramified at $v$ and not at $\bar v$ (L4). Hence $K' \not\subseteq F$. $\square$

Computed inputs (PARI/GP over $\mathbb{Q}(i)$, script gp/r18b_l16_ent.gp, degree-1 primes with $p \le 10^6$, 78,336 primes): L1 (ellglobalred) both curves good at $v$ and $\bar v$; every odd prime of bad reduction has conductor exponent 1 (multiplicative), above 13, 17, 97 for $E$ and 13, 17, 29, 97 for $E'$; L2 counts as above (for $E$: $u \equiv 3$ at 13,069 primes, discriminant square 29,374 and non-square 32,557; for $E'$: 13,125, 29,424, 32,700); L3 (finite cross-check of Step 2) every $\ell$ in 7..199 has a witness prime for both curves; L4 (rnfdisc) $K'/K$ has discriminant valuation 1 at $v$, 0 at $\bar v$; $K(\sqrt 5)/K$ has 1 at both. The same facts were first computed by an independent Python implementation (point counts by Legendre sums; script r16_l16_pair.py).

**The type in $K'$ (and the failure).** For a degree-1 prime $P = (\pi)$ of $K$ with residue map $i \mapsto r$, $(1+2r)(1-2r) = 5$, so "$P$ inert in $K'$" splits into two types: $\tau'_+$ ($p \equiv \pm1 \bmod 5$) and $\tau'_-$ ($p \equiv \pm 2 \bmod 5$).

- $\tau'_-$ is obstructed. Over a degree-1 $P$ the $K'$-orbit has length 2, so the block polynomial on each curve is $\det(T^2 - M^2) = T^4 - (t^2 - 2\nu)T^2 + \nu^2$ ($t = \mathrm{tr} M$). Supersingular shape requires $t^2 = (2 - b_1)\nu$ with $b_1 \in \{2, 1, 0, -1, -2\}$. The 2-adic computation of 7.1 gives $t \equiv 2 \bmod 4$, so $v_2(t^2) = 2$, which forces $b_1 = -2$, $t^2 = 4\nu$, the same tuple in every component; at $\ell = 5$ this makes $\nu$ a square in $\mathbb{Z}_5^*$, while on $\tau'_-$ the multiplier is a non-square mod 5.
- Some type inside $\tau'_+$ is not obstructed: by linear disjointness there is $g_0 \in \mathrm{Gal}(FK'/K)$ trivial on $F$ and non-trivial on $K'$; then $M = I$, $\nu = 1$, $t = 2$, $t^2 = 4\nu$ in every component, tuple $(1, -2, 1)$. $g_0$ fixes $\sqrt 5 \in F$, so it lies over $\tau'_+$; its type $\tau'_0$ has positive density (Chebotarev).
- Over $K'$ the count along $\tau'_0$ is $\delta = 1/2 + 1/2 = 1$ (for an orbit of length 2 over a degree-1 prime the polynomial on each curve is determined by $a_P^2 - 2p$, about $\sqrt p$ choices each), so $\mathrm{ssdim}(A_{K'}) \le 2$, while $\mathrm{ssdim}(A_K) = 4$ (7.3) and the supersingular sets agree up to finitely many primes (Lemma above).

So the supersingular dimension is not invariant under base change, and a statement using only the Galois image of $A$ over its given field would predict "finitely many" for $A/K$ and allow "infinitely many" for $A/K'$, for one supersingular set. With exclusion over every model, $\tau'_0$ is excluded through the model $A$ over $K$; this is why the statement quantifies over every abelian variety isogenous to $A$ over a finite extension (first companion on the candidate page).

What the checks covered. Linear disjointness: the first agent's Steps 1, 2 and 4 were confirmed by a second agent (own proof first); Step 3 in the first draft ("perfect and solvable, hence trivial") was wrong, since $G'$ is not solvable; the corrected Step 3 above (parts (a)–(c)) was written by a third agent and confirmed by a fourth (own proof first). The split into $\tau'_\pm$ and the witness $g_0$: found by the second agent, written out by the third, confirmed by the fourth, with a numerical check (script r17_r13_check.py, $p \le 20000$): the joint event $a^2 \equiv 4p \bmod 5$ for both curves occurs at 109 of 558 $K'$-inert primes with $p \equiv \pm 1 \bmod 5$ and at 0 of 565 with $p \equiv \pm 2 \bmod 5$. Standard inputs: Serre's criterion (1972, Prop. 19) and Serre's lemma for $\ell = 5$; Goursat; $\mathrm{Aut}(A_5) = PGL_2(\mathbb{F}_5)$; Dickson's classification; Serre–Raynaud tame inertia and the Tate curve; Néron–Ogg–Shafarevich; Jordan–Hölder; Weil pairing.

## 8. What these results do for the statement

- Proposition C1 forces the element-level wording ("contains an element of the Galois image that ... excludes"), not "a positive-density set of non-excluded primes".
- Section 7.4 forces the clause "any abelian variety isogenous to it over a finite extension".
- Theorems L15a and L15b show the right-hand side never fails for a local reason at complex conjugation: every finiteness instance of the statement has to come from the count (condition (ii)). This is also why no finite case can be produced by local obstructions alone.
- Section 7.3 gives a concrete prediction of finiteness (for $E \times E'$ over $\mathbb{Q}(i)$ under (H)); it is not proved and cannot be checked by computation. The rates it implies are part of the evidence on the candidate page.

## 9. One-writer drafts (not claimed)

These were written by one agent and not re-derived by a second; nothing on the candidate page rests on them as proved.

- **Repaired L14** (an obstructed type contains no supersingular prime beyond an explicit bound) and its ingredient **15.1b** (for $X/\mathbb{F}_p$ supersingular of dimension $h$ and odd $p > 4h + 1$ the Weil polynomial has vanishing odd coefficients and even ones $b_j p^j$ with $(b_j)$ a cyclotomic tuple; centre variant with bound $p > 2d[F:\mathbb{Q}] + 1$). The earlier form of L14 was read by a second agent who found gaps; the repaired form has one writer. It explains why exclusion should bite on actual supersingular primes; for $E \times E'$ over $\mathbb{Q}(i)$ the needed consequence (no supersingular prime of degree 1) has the elementary proof of 7.1 instead.
- **L16b** (growth exponents are invariant under base change along corresponding types) and **L16c** (if all endomorphisms are defined over $K$, non-obstruction lifts to extensions). The upper bound $\delta(\tau'_0) \le 1$ used in 7.4 is the elementary count stated there, not L16b.
- The claim that a $\mathbb{Q}$-curve factor contributes $1/2$ to $\delta$ at degree-2 types (a sketch; the drop is visible only adelically).
- That every type inside $\tau'_+$ (not only $\tau'_0$) is unobstructed.
- A suggestion that Proposition C1g(iii) for $y = 1$ holds for every $A$ without an open-image hypothesis (via Larsen–Pink and Frobenius tori): one reader's sketch.

## 10. Standard inputs not re-derived

Opened by our agents in earlier rounds: Elkies 1989 (theorem statement), Walji arXiv:1307.5346 (introduction), Katz 2009 (sections 0–1). Not opened (paywalled or not needed): Serre 1972 (open image, Prop. 19, the lemma for $\ell \ge 5$, independence), Kottwitz (isocrystals with additional structure), Faltings.

- Serre's open image theorem for non-CM elliptic curves (one prime and adelic); its extension to products of pairwise non-isogenous non-CM curves [Prod] (Serre 1972 sec. 6 for two curves; Goursat–Ribet lemma on $\mathfrak{sl}_2^n$ plus Faltings' isogeny theorem for $n$ curves); Serre's open image in $GSp_{2g}$ for $\mathrm{End} = \mathbb{Z}$ and $g$ odd or $g = 2, 6$ (only in C1g(iii)).
- Serre's independence theorem (C1g).
- Serre's criterion (1972, Prop. 19) and Serre's lemma (closed subgroups of $SL_2(\mathbb{Z}_\ell)$ onto $SL_2(\mathbb{F}_\ell)$, $\ell \ge 5$); Goursat's lemma; Dickson's classification; $\mathrm{Aut}(A_5) = PGL_2(\mathbb{F}_5)$; Jordan–Hölder; non-trivial pro-$p$ groups have non-trivial abelian quotients.
- Serre–Raynaud (tame inertia at primes of good reduction with $e < \ell - 1$), the Tate curve, Néron–Ogg–Shafarevich.
- Kottwitz: uniqueness of the basic class of $B(G, \mu)$ and its Newton point as the Frobenius average of $\mu$.
- Riemann relations (positivity of $\psi(x, h(i)y)$); the Mumford–Tate group lies in $GSp(V, \psi)$ and contains $w$; End of a Hodge structure = commutant of its Mumford–Tate group.
- Artin comparison $V_\ell(A) = H_1(A(\mathbb{C}), \mathbb{Q}) \otimes \mathbb{Q}_\ell$, compatible with endomorphisms and with complex conjugation at a real place; induced-module description of $V_\ell(\mathrm{Res}\,A)$; Weil pairing ($\nu$ = cyclotomic character).
- Hasse bound; Chebotarev; Dirichlet; Haar-nullity of zero sets of non-zero polynomials.

## 11. Open parts

- The statement itself, in both directions. No abelian variety without CM is known to have finitely many supersingular primes; over totally imaginary fields even $g = 1$ is open (Elkies' question).
- The finiteness prediction for $E \times E'$ over $\mathbb{Q}(i)$ (Section 7.3).
- Proposition C1g(iii) without an open-image hypothesis; whether every blocked coset is of type (a) or (b); positivity of the non-excluded part on blocked cosets; CM of dimension $\ge 2$ with odd-order action on the CM algebra.
- The one-writer drafts of Section 9, in particular the repaired L14.
- Whether a finer exclusion (through all Hodge classes, not only the centre of the endomorphism algebra) ever changes the answer, and whether non-congruence obstructions of Katz's weight-2 type can occur for supersingular reduction at the threshold.
