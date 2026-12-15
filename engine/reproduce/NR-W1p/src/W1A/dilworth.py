#!/usr/bin/env python3
"""W1A: intersection-point configurations in P^4 over F_p (p large, random = generic):
 (i) t generic planes, points = pairwise intersections (C(t,2) points);
 (ii) t generic solids (hyperplanes), points = 4-wise intersections (C(t,4) points; Dilworth-truncation type);
 (iii) a generic lines and b generic solids, points = line ∩ solid (ab points);
 (iv) t generic solids and a generic planes? points = plane ∩ two solids ... (plane∩H_i∩H_j = point): a*C(t,2).
Blocks for gfeval."""
import random, itertools, sys
P = 1000003; random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 5)
def rv(): return [random.randrange(P) for _ in range(5)]
def nullspace(rows):
    M = [r[:] for r in rows]; piv = []; r = 0
    for c in range(5):
        s = next((i for i in range(r, len(M)) if M[i][c]), None)
        if s is None: continue
        M[r], M[s] = M[s], M[r]; iv = pow(M[r][c], P-2, P); M[r] = [x*iv % P for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c]:
                f = M[i][c]; M[i] = [(x - f*y) % P for x, y in zip(M[i], M[r])]
        piv.append(c); r += 1
    out = []
    for c in range(5):
        if c in piv: continue
        v = [0]*5; v[c] = 1
        for i, pc in enumerate(piv): v[pc] = (-M[i][c]) % P
        out.append(v)
    return out
# a subspace given by its equations (rows of dual vectors); intersection = union of equations
def eqs_of_span(vecs): return nullspace(vecs)
def emit(tag, pts):
    if 5 <= len(pts) <= 128: print(f"{tag} {P} {len(pts)}\n" + "\n".join(" ".join(map(str, v)) for v in pts))
for t in range(4, 17):
    planes = [eqs_of_span([rv(), rv(), rv()]) for _ in range(t)]
    pts = []
    for i, j in itertools.combinations(range(t), 2):
        ns = nullspace(planes[i] + planes[j]); assert len(ns) == 1; pts.append(ns[0])
    emit(f"plane_pairs_t{t}", pts)
for t in range(5, 10):
    sol = [[rv()] for _ in range(t)]
    pts = []
    for c in itertools.combinations(range(t), 4):
        ns = nullspace(sum((sol[i] for i in c), [])); assert len(ns) == 1; pts.append(ns[0])
    emit(f"solid_4wise_t{t}", pts)
for a in range(2, 12):
    for b in range(2, 12):
        L = [eqs_of_span([rv(), rv()]) for _ in range(a)]; H = [[rv()] for _ in range(b)]
        pts = [nullspace(l + h)[0] for l in L for h in H]
        emit(f"line_solid_a{a}_b{b}", pts)
for t in range(2, 9):
    for a in range(1, 6):
        H = [[rv()] for _ in range(t)]; PL = [eqs_of_span([rv(), rv(), rv()]) for _ in range(a)]
        pts = [nullspace(pl + H[i] + H[j])[0] for pl in PL for i, j in itertools.combinations(range(t), 2)]
        emit(f"plane_solidpairs_t{t}_a{a}", pts)
