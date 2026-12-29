#!/usr/bin/env python3
"""Independent check of the r66 C2 claim (written from the statement only)."""
import itertools, sys
from fractions import Fraction
import numpy as np

R = ['r%d' % i for i in range(5)]; C = ['c%d' % i for i in range(5)]
ADJ = {'c0': ['r1','r2','r3','r4'], 'c1': ['r1','r2','r3','r4'], 'c2': ['r3','r4'],
       'c3': ['r0','r4'], 'c4': ['r0','r3']}
EDGES = sorted((r, c) for c, rs in ADJ.items() for r in rs)
assert len(EDGES) == 14
V = R + C
nbr = {v: [] for v in V}
for r, c in EDGES:
    nbr[r].append(c); nbr[c].append(r)
eidx = {}
for i, (r, c) in enumerate(EDGES):
    eidx[frozenset((r, c))] = i

out = []
def say(*a):
    s = ' '.join(str(x) for x in a); out.append(s); print(s)

# ---- (a) connectivity, matching
def connected(vs):
    vs = set(vs)
    if not vs: return True
    st = [next(iter(vs))]; seen = set(st)
    while st:
        v = st.pop()
        for w in nbr[v]:
            if w in vs and w not in seen:
                seen.add(w); st.append(w)
    return seen == vs
two_conn = connected(V) and all(connected([u for u in V if u != v]) for v in V)
say('connected:', connected(V), ' 2-connected:', two_conn)
pms = [p for p in itertools.permutations(range(5))
       if all(('r%d' % i, 'c%d' % p[i]) in EDGES for i in range(5))]
say('perfect matchings:', len(pms), pms)

# ---- automorphisms (bipartition-preserving and bipartition-swapping)
Eset = set(frozenset(e) for e in EDGES)
auts = []
for side_swap in (False, True):
    for pr in itertools.permutations(range(5)):
        for pc in itertools.permutations(range(5)):
            def f(v, pr=pr, pc=pc, sw=side_swap):
                i = int(v[1]); k = v[0]
                if not sw:
                    return ('r%d' % pr[i]) if k == 'r' else ('c%d' % pc[i])
                return ('c%d' % pr[i]) if k == 'r' else ('r%d' % pc[i])
            if all(frozenset((f(a), f(b))) in Eset for a, b in EDGES):
                auts.append({v: f(v) for v in V})
say('|Aut(G)| =', len(auts))

# ---- rotation systems
def cyc_orders(lst):
    if len(lst) <= 2: return [tuple(lst)]
    first = lst[0]
    return [(first,) + p for p in itertools.permutations(lst[1:])]
deg4 = [v for v in V if len(nbr[v]) > 2]
say('degree>2 vertices:', deg4)
def faces_of(rot):
    nxt = {}
    for v in V:
        o = rot[v]
        for j, w in enumerate(o):
            nxt[(v, w)] = o[(j + 1) % len(o)]
    darts = set((u, v) for u in V for v in nbr[u])
    fs = []
    while darts:
        d0 = darts.pop(); face = [d0]; d = d0
        while True:
            u, v = d
            w = nxt[(v, u)]          # next dart: at v, successor of u in rotation
            d = (v, w)
            if d == d0: break
            darts.discard(d); face.append(d)
        fs.append(face)
    return fs
embeds = []
for choice in itertools.product(*[cyc_orders(nbr[v]) for v in deg4]):
    rot = {v: tuple(nbr[v]) for v in V}
    for v, o in zip(deg4, choice): rot[v] = o
    fs = faces_of(rot)
    if len(V) - len(EDGES) + len(fs) == 2:
        fe = frozenset(frozenset(frozenset(d) for d in f) for f in fs)
        embeds.append((rot, fs, fe))
say('rotation systems:', 6 ** len(deg4), ' planar ones:', len(embeds))
facesets = {}
for rot, fs, fe in embeds:
    facesets.setdefault(fe, fs)
say('distinct face sets (embeddings up to mirror):', len(facesets))
def img(fe, a):
    return frozenset(frozenset(frozenset(a[x] for x in e) for e in f) for f in fe)
classes = []
for fe in facesets:
    if not any(img(fe, a) in cl for cl in classes for a in auts[:1]) and \
       not any(any(img(fe, a) == g for a in auts) for cl in classes for g in cl):
        classes.append({fe})
    else:
        for cl in classes:
            if any(any(img(fe, a) == g for a in auts) for g in cl):
                cl.add(fe); break
say('embedding types modulo Aut(G):', len(classes))
def face_cycle(face):
    return [d[0] for d in face]
types = []
for k, cl in enumerate(classes):
    fe = next(iter(cl)); fs = facesets[fe]
    lens = sorted(len(f) for f in fs)
    say(' type %d: %d face sets, face lengths %s' % (k, len(cl), lens))
    for f in fs: say('    face', '-'.join(face_cycle(f)))
    types.append(fs)

# ---- (b) signings
def Bmat(signs):
    B = [[0] * 5 for _ in range(5)]
    for i, (r, c) in enumerate(EDGES):
        B[int(r[1])][int(c[1])] = signs[i]
    return B
def charcoeffs(B):
    """e_k of det(xI + M), M = B B^T, exact (Faddeev-LeVerrier with Fractions)."""
    n = 5
    M = [[sum(B[i][k] * B[j][k] for k in range(n)) for j in range(n)] for i in range(n)]
    # char poly p(x) = det(xI - M) = x^n + c1 x^{n-1} + ... ; det(xI+M) has e_k = (-1)^k c_k
    Mk = [[Fraction(0)] * n for _ in range(n)]; c = [Fraction(1)]
    I = [[Fraction(int(i == j)) for j in range(n)] for i in range(n)]
    for k in range(1, n + 1):
        A = [[sum(M[i][t] * (Mk[t][j]) for t in range(n)) + (M[i][j] * c[-1] if True else 0) for j in range(n)] for i in range(n)]
        # Faddeev: Mk = M*Mk_prev + c_{k-1} M ; c_k = -tr(Mk)/k
        Mk = A
        ck = -sum(Mk[i][i] for i in range(n)) / k
        c.append(ck)
    # The above computes M_k = M (M_{k-1} + c_{k-1} I); fine.
    e = [(-1) ** k * c[k] for k in range(1, n + 1)]
    assert all(x.denominator == 1 for x in e)
    return tuple(int(x) for x in e)
def energy(signs):
    return 2 * float(np.linalg.svd(np.array(Bmat(signs), float), compute_uv=False).sum())
def face_flux(signs, face):
    p = 1
    for d in face: p *= signs[eidx[frozenset(d)]]
    return p

allS = list(itertools.product((1, -1), repeat=14))
Bs = np.zeros((len(allS), 5, 5))
for n, s in enumerate(allS):
    for i, (r, c) in enumerate(EDGES):
        Bs[n, int(r[1]), int(c[1])] = s[i]
Es = 2 * np.linalg.svd(Bs, compute_uv=False).sum(axis=1)
say('max E over all 2^14 signings: %.10f   min: %.10f' % (Es.max(), Es.min()))
# switching classes: use the face fluxes of type 0 (5 independent faces determine the class)
fs0 = types[0]
cls = {}
for n, s in enumerate(allS):
    key = tuple(face_flux(s, f) for f in fs0)
    cls.setdefault(key, []).append(n)
say('switching classes (by fluxes of embedding type 0):', len(cls))
clsinfo = {}
for key, ns in cls.items():
    e = charcoeffs(Bmat(allS[ns[0]]))
    spread = float(Es[ns].max() - Es[ns].min())
    # exactness check of e_k across the class (sample a few)
    for m in ns[:: max(1, len(ns) // 7)]:
        assert charcoeffs(Bmat(allS[m])) == e
    clsinfo[key] = (float(Es[ns[0]]), e, spread, len(ns))
best = max(clsinfo.values(), key=lambda t: t[0])
say('best class: E=%.10f e=%s' % (best[0], best[1]))
say('all classes sorted by E (E, e_k, #signings, E spread within class):')
for key, (E, e, sp, cnt) in sorted(clsinfo.items(), key=lambda kv: -kv[1][0]):
    say('  %.10f %s %d spread=%.1e fluxes(type0)=%s' % (E, e, cnt, sp, key))
# Lieb rule per embedding type
for k, fs in enumerate(types):
    want = [(-1 if len(f) % 4 == 0 else 1) for f in fs]
    ns = [n for n, s in enumerate(allS) if [face_flux(s, f) for f in fs] == want]
    vals = sorted(set((round(float(Es[n]), 10), charcoeffs(Bmat(allS[n]))) for n in ns[:: max(1, len(ns) // 20)] + ns[:1]))
    Ev = sorted(set(np.round(Es[ns], 10)))
    say('type %d Lieb-rule signings: %d, E values %s, e_k (sampled) %s' % (k, len(ns), Ev, vals))
    say('   gap to max: %.10f' % (Es.max() - max(Es[ns])))

# ---- extra: every face set separately; automorphisms with/without side swap; numpy cross-check of e_k
say('--- per face set ---')
noswap = [a for a in auts if a['r0'].startswith('r')]
say('|Aut| preserving sides:', len(noswap), ' swapping sides:', len(auts) - len(noswap))
fslist = list(facesets.items())
for j, (fe, fs) in enumerate(fslist):
    want = [(-1 if len(f) % 4 == 0 else 1) for f in fs]
    ns = [n for n, s in enumerate(allS) if [face_flux(s, f) for f in fs] == want]
    say(' face set %d lengths %s; Lieb signings %d; E values %s; e_k %s' % (j, sorted(len(f) for f in fs), len(ns),
        sorted(set(np.round(Es[ns], 10).tolist())), sorted(set(charcoeffs(Bmat(allS[n])) for n in ns[::64]))))
    for f in fs: say('    ', len(f), '-'.join(face_cycle(f)))
# classes under side-preserving automorphisms only
cl2 = []
for fe, fs in fslist:
    for cl in cl2:
        if any(img(fe, a) == g for a in noswap for g in cl):
            cl.add(fe); break
    else:
        cl2.append({fe})
say('embedding types modulo side-preserving Aut:', len(cl2))
# numpy cross-check of e_k for best and Lieb classes
for key, (E, e, sp, cnt) in clsinfo.items():
    n0 = cls[key][0]; B = np.array(Bmat(allS[n0]), float)
    p = np.poly(B @ B.T)  # det(xI - M)
    e2 = tuple(int(round(((-1) ** k) * p[k])) for k in range(1, 6))
    assert e2 == e, (e, e2)
say('numpy char-poly cross-check of all 32 class e_k: OK')
