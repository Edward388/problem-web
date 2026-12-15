#!/usr/bin/env python3
"""W1A: algebraic / incidence-structured rank-5 point sets over small prime fields (n <= 128), blocks for gfeval.
Quadrics, hyperplane / subspace complements, unions of subspaces, normal rational curves with secant points,
cones, random subsets of these."""
import itertools, random
random.seed(7)
def pts(p):
    out = []
    for v in itertools.product(range(p), repeat=5):
        nz = [x for x in v if x]
        if nz and nz[0] == 1: out.append(list(v))
    return out
def dot(a, b, p): return sum(x*y for x, y in zip(a, b)) % p
blocks = []
def emit(tag, p, S):
    S = [list(v) for v in S]
    if 5 <= len(S) <= 128: blocks.append(f"{tag} {p} {len(S)}\n" + "\n".join(" ".join(map(str, v)) for v in S))
for p in (2, 3, 5, 7):
    P = pts(p)
    forms = {
        'parabolic': lambda v: (v[0]*v[0] + v[1]*v[2] + v[3]*v[4]) % p,
        'cone_hyp': lambda v: (v[1]*v[2] + v[3]*v[4]) % p,          # cone over hyperbolic quadric of PG(3,p)
        'cone_conic2': lambda v: (v[0]*v[0] - v[1]*v[2]) % p,       # cone with line vertex over a conic
        'pair_planes': lambda v: (v[0]*v[1]) % p,                   # two hyperplanes
        'cubic': lambda v: (v[0]**3 + v[1]**3 + v[2]**3 + v[3]**3 + v[4]**3) % p,
        'fermat2': lambda v: (v[0]**2 + v[1]**2 + v[2]**2 + v[3]**2 + v[4]**2) % p,
    }
    for name, f in forms.items():
        Z = [v for v in P if f(v) == 0]; C = [v for v in P if f(v) != 0]
        emit(f"{name}_zero_p{p}", p, Z); emit(f"{name}_compl_p{p}", p, C)
        for t in range(4):
            if len(Z) > 20: emit(f"{name}_zero_p{p}_rand{t}", p, random.sample(Z, min(len(Z), random.randint(15, 60))))
    # subspace complements: PG minus a line / plane / solid
    for k, name in ((3, 'line'), (2, 'plane'), (1, 'solid')):
        # subspace: last k coordinates' complement... subspace = {v : v[0..k-1] = 0}
        emit(f"PGminus_{name}_p{p}", p, [v for v in P if any(v[:k])])
        emit(f"only_{name}_union_pt_p{p}", p, [v for v in P if not any(v[:k])] + [[1,1,1,1,1]] if p > 1 else [])
    # union of two planes meeting in a point, of a plane and a line skew, of two lines + plane
    pl1 = [v for v in P if v[3] == 0 and v[4] == 0]; pl2 = [v for v in P if v[0] == 0 and v[1] == 0]
    emit(f"twoplanes_p{p}", p, pl1 + [v for v in pl2 if v not in pl1])
    # normal rational curve + secant points
    nrc = [[1, t, t*t % p, t**3 % p, t**4 % p] for t in range(p)] + [[0, 0, 0, 0, 1]]
    emit(f"nrc_p{p}", p, nrc)
    sec = []
    for a, b in itertools.combinations(nrc, 2):
        for c in range(1, p):
            w = [(x + c*y) % p for x, y in zip(a, b)]
            nz = [x for x in w if x]; inv = pow(nz[0], p-2, p); w = [x*inv % p for x in w]
            if w not in sec and w not in nrc: sec.append(w)
    emit(f"nrc_secants_p{p}", p, nrc + sec)
    for t in range(6): emit(f"nrc_rsec_p{p}_{t}", p, nrc + random.sample(sec, min(len(sec), random.randint(3, 40))))
    # AG(4,p) and its subsets
    AG = [v for v in P if v[0] == 1]; emit(f"AG4_p{p}", p, AG)
    for t in range(6): emit(f"AG4_rand_p{p}_{t}", p, random.sample(AG, min(len(AG), random.randint(10, 60))))
print("\n".join(blocks))
