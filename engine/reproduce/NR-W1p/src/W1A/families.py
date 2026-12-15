#!/usr/bin/env python3
"""W1A refute-side: structured rank-5 configurations over F_p (p = 1000003, random coefficients ~ generic).
Prints blocks for gfeval (tag p n + vectors). Families: generic lines / planes / solids with many points,
cones, rank-4 configurations plus points off the solid, mixtures. Usage: python3 families.py [seed] | gfeval"""
import random, sys
P = 1000003
random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
def rv(): return [random.randrange(P) for _ in range(5)]
def comb(vs): 
    v = [0]*5
    for u in vs:
        c = random.randrange(1, P)
        v = [(a + c*b) % P for a, b in zip(v, u)]
    return v
def onspan(basis, m): return [comb(basis) for _ in range(m)]
out = []
def emit(tag, pts):
    if len(pts) > 64 or len(pts) < 5: return
    out.append(f"{tag} {P} {len(pts)}\n" + "\n".join(" ".join(map(str, v)) for v in pts))
# F0 uniform
for n in range(6, 65, 2): emit(f"U5_{n}", [rv() for _ in range(n)])
# F1 k generic lines with l points + g generic points
for k in range(1, 13):
    for l in range(2, 16):
        for g in (0, 1, 2, 4, 8):
            pts = []
            for _ in range(k): pts += onspan([rv(), rv()], l)
            pts += [rv() for _ in range(g)]
            emit(f"lines_k{k}_l{l}_g{g}", pts)
# F2 k generic planes with m generic points + g
for k in range(1, 8):
    for m in range(3, 16):
        for g in (0, 1, 3, 6):
            pts = []
            for _ in range(k): pts += onspan([rv(), rv(), rv()], m)
            pts += [rv() for _ in range(g)]
            emit(f"planes_k{k}_m{m}_g{g}", pts)
# F2b k solids with m points
for k in range(1, 6):
    for m in range(4, 16):
        for g in (0, 1, 3):
            pts = []
            for _ in range(k): pts += onspan([rv(), rv(), rv(), rv()], m)
            pts += [rv() for _ in range(g)]
            emit(f"solids_k{k}_m{m}_g{g}", pts)
# F3 cone: apex + k lines through apex with l points each (+ apex included or not)
for k in range(3, 16):
    for l in range(1, 8):
        for ap in (0, 1):
            O = rv(); pts = [O] if ap else []
            for _ in range(k):
                d = rv(); pts += [comb([O, d]) for _ in range(l)]
            emit(f"cone_k{k}_l{l}_apex{ap}", pts)
# F4 rank-4 config (two skew lines a,b in a solid) + h points off the solid (generic)
for a in range(2, 20):
    for b in range(2, 20):
        for h in (1, 2, 3, 5, 8):
            B = [rv() for _ in range(4)]
            pts = onspan(B[:2], a) + onspan(B[2:], b) + [rv() for _ in range(h)]
            emit(f"skew2_a{a}_b{b}_h{h}", pts)
# F5 three lines pairwise skew in PG(4) spanning rank 5, plus generic points
for l in range(2, 16):
    for g in range(0, 6):
        L = [[rv(), rv()] for _ in range(3)]
        pts = sum((onspan(x, l) for x in L), []) + [rv() for _ in range(g)]
        emit(f"lines3_l{l}_g{g}", pts)
# F6 planes through a common line (pencil of planes) with m extra points each
for k in range(2, 12):
    for m in range(1, 8):
        for lp in (0, 2, 3):
            A, Bv = rv(), rv(); pts = onspan([A, Bv], lp)
            for _ in range(k):
                c = rv(); pts += [comb([A, Bv, c]) for _ in range(m)]
            emit(f"pencil_k{k}_m{m}_lp{lp}", pts)
# F7 planes through a common point
for k in range(2, 10):
    for m in range(2, 8):
        O = rv(); pts = [O]
        for _ in range(k):
            a, b = rv(), rv(); pts += [comb([O, a, b]) for _ in range(m)]
        emit(f"starplanes_k{k}_m{m}", pts)
# F8 line + plane skew (direct sum U2 + U3, sanity) and line + solid
for a in range(2, 30, 3):
    for b in range(3, 30, 3):
        B = [rv() for _ in range(5)]
        emit(f"sumL_P_a{a}_b{b}", onspan(B[:2], a) + onspan(B[2:], b))
print("\n".join(out))
