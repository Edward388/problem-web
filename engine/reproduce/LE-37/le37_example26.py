#!/usr/bin/env python3
"""LE-37: reproduce the two findings on arXiv:2612.30816v1 (Y. Wu, J. Y. Hyun), Example 26.

Finding 1 (typo): the seed code has length g_2(6,65) = 132, not 131; a binary
[131,6,65] code violates the Griesmer bound.
Finding 2 (proof error): with the same deleted subspaces U_1..U_5 for both
constructions, C_A = S_6(4) minus the U_i and C_B = [G_0 | S_6] have the same
multiset of columns, so they are the same code up to column order and the
argument for non-equivalence does not hold as written.
The conclusion of Example 26 remains true: the flag placement for C_A gives a
[195,6,97] code with 3 points of multiplicity 0, while every C_B has none.

Exact computation over F_2^6; points of PG(5,2) are the integers 1..63.
Standard library only. Run: python3 -I le37_example26.py
"""
import random

K = 6
PTS = list(range(1, 1 << K))
results = []


def check(name, ok):
    results.append(ok)
    print(("PASS " if ok else "FAIL ") + name)


def dot(a, x):
    return bin(a & x).count("1") & 1


def span(gens):
    s = {0}
    for g in gens:
        s |= {v ^ g for v in s}
    return s


def e(i):
    return 1 << (i - 1)


def griesmer(k, d):
    return sum(-(-d // (1 << i)) for i in range(k))


def arrangement(h, blocks):
    """Solomon-Stiffler: h copies of S_6; from block j remove pairwise
    disjoint subspaces. Returns the column multiplicity of each point."""
    assert len(blocks) <= h
    mult = {x: h for x in PTS}
    for blk in blocks:
        used = set()
        for gens in blk:
            S = span(gens) - {0}
            assert len(S) == (1 << len(gens)) - 1
            assert not (S & used)
            used |= S
            for x in S:
                mult[x] -= 1
    assert min(mult.values()) >= 0
    return mult


def weights(mult):
    wd = {}
    for a in PTS:
        w = sum(m for x, m in mult.items() if dot(a, x))
        wd[w] = wd.get(w, 0) + 1
    return dict(sorted(wd.items()))


def rank(vs):
    basis = []
    for v in vs:
        for b in basis:
            v = min(v, v ^ b)
        if v:
            basis.append(v)
    return len(basis)


def columns(mult):
    return [x for x in PTS for _ in range(mult[x])]


def lcp_partner(cols, tries=2000, seed=1):
    """Lemma 7 / Corollary 8 of the paper: write G = [I_6 | M] and look for a
    column permutation sigma of M with I_6 + M sigma(M)^T nonsingular."""
    piv, basis = [], []
    for j, c in enumerate(cols):
        v = c
        for b in basis:
            v = min(v, v ^ b)
        if v:
            basis.append(v)
            piv.append(j)
        if len(piv) == K:
            break
    P = [cols[j] for j in piv]
    table = {}
    for t in range(1, 1 << K):
        v = 0
        for i in range(K):
            if (t >> i) & 1:
                v ^= P[i]
        table[v] = t
    M = [table[cols[j]] for j in range(len(cols)) if j not in set(piv)]
    rnd = random.Random(seed)
    for t in range(tries):
        sig = list(range(len(M)))
        if t:
            rnd.shuffle(sig)
        rows = [1 << i for i in range(K)]
        for u, s in zip(M, sig):
            for i in range(K):
                if (u >> i) & 1:
                    rows[i] ^= M[s]
        if rank(rows) == K:
            return True
    return False


# Finding 1: seed length
print("g_2(6,65) =", griesmer(6, 65), " g_2(6,97) =", griesmer(6, 97))
check("g_2(6,65) = 65+33+17+9+5+3 = 132", griesmer(6, 65) == 132)
check("3*63 - (1+3+7+15+31) = 132 and 195 - 63 = 132",
      3 * 63 - (1 + 3 + 7 + 15 + 31) == 132 and 195 - 63 == 132)
check("a [131,6,65] binary code violates the Griesmer bound (131 < 132)",
      131 < griesmer(6, 65))
check("g_2(6,97) = 195", griesmer(6, 97) == 195)

# Finding 2: same subspaces for both constructions
U1, U2 = [e(6)], [e(5), e(6)]
U3 = [e(1), e(2), e(3)]
U4 = [e(1), e(2), e(3), e(4)]
U5 = [e(1), e(2), e(3), e(4), e(5)]
F = [[U5, U1], [U4, U2], [U3]]          # valid seed arrangement, h = 3
seed = arrangement(3, F)
ws = weights(seed)
print("seed C_0: n =", sum(seed.values()), " d =", min(ws), " rank =", rank(columns(seed)))
check("seed C_0 = S_6(3) minus U_1..U_5 is a [132,6,65] code",
      sum(seed.values()) == 132 and min(ws) == 65 and rank(columns(seed)) == 6)
multB = {x: seed[x] + 1 for x in PTS}   # C_B = [G_0 | S_6]
multA = arrangement(4, F + [[]])        # C_A = S_6(4) minus the same U_i
wB, wA = weights(multB), weights(multA)
print("C_B weight distribution:", wB)
print("C_A weight distribution:", wA)
check("C_A and C_B are both [195,6,97]",
      sum(multA.values()) == sum(multB.values()) == 195 and min(wA) == min(wB) == 97)
check("same U_i: C_A and C_B have identical column multisets (equivalent codes)",
      multA == multB)
check("same U_i: every point occurs in C_A, so C_A contains a full simplex block",
      min(multA.values()) >= 1)

# Conclusion still true: flag placement for C_A
V1, V2 = [e(6)], [e(1), e(2)]
V3, V4, V5 = U3, U4, U5
multF = arrangement(4, [[V5, V1], [V4], [V3], [V2]])
wF = weights(multF)
zF = sum(1 for x in PTS if multF[x] == 0)
print("C_A (flag) weight distribution:", wF)
check("flag C_A is a [195,6,97] code of rank 6",
      sum(multF.values()) == 195 and min(wF) == 97 and rank(columns(multF)) == 6)
check("flag C_A has exactly 3 points of multiplicity 0", zF == 3)
check("every C_B = [G_0 | S_6] has multiplicity >= 1 everywhere (seed removes a point at most 3 times)",
      all(m >= 0 for m in seed.values()) and min(multB.values()) >= 1)
check("flag C_A is not equivalent to any C_B (multiplicity-0 count is a GL(6,2) invariant)",
      zF != 0)
check("flag C_A and this C_B have different weight distributions", wF != wB)
check("LCP partner exists for C_B (I_6 + M sigma(M)^T nonsingular)", lcp_partner(columns(multB)))
check("LCP partner exists for flag C_A", lcp_partner(columns(multF)))

print("ALL PASS" if all(results) else "SOME CHECKS FAILED")
