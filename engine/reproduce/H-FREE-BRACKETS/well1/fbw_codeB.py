#!/usr/bin/env python3
"""H-FREE-BRACKETS well step 1, code B (abstract structure constants, ad-matrices, block echelon form mod p)..
Independent of code A: sl_n (E_ij / H_i formulas, step-2 fb_codeB.sc_sln), so_n (M_ij formula, step-3 fb3_codeB.sc_so),
sp_2m (integer structure constants of an explicit basis, coordinates read off leading positions, exact over Z),
G2 / F4 (step-2 fb_codeB: 3-form stabiliser / cubic-norm stabiliser), E6 / E7 / E8 by the Frenkel-Kac construction from the root
lattice: g = h + sum C e_a, [h_i, e_b] = (a_i, b) e_b, [e_a, e_b] = eps(a, b) e_(a+b) if a + b is a root, [e_a, e_-a] = -a (in h),
eps the bimultiplicative 2-cocycle eps(a_i, a_j) = -1 if i = j or (i < j and a_i, a_j adjacent), +1 otherwise.
Usage: python3 -I fbw_codeB.py <unit> <g> <seed> <prime> [check]
Prints 'RUN B <unit> g=.. seed=.. p=.. dim=.. dims=.. W=.. verdict=YES|DEF checks=...'.
"""
import os, sys, random
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fbw_common as C
import fb_codeB as B0
_B0_ALGEBRA = B0.algebra   # step-2 constructions of G2 / F4 (fb3_codeB replaces B0.algebra on import)
import fb3_codeB as B3

mm, Span, rref_block = B0.mm, B0.Span, B0.rref_block

def roots_E(r):
    A = C.cartan_E(r)
    ip = lambda a, b: sum(a[i] * A[i][j] * b[j] for i in range(r) for j in range(r))
    simple = [tuple(1 if j == i else 0 for j in range(r)) for i in range(r)]
    pos = list(simple); seen = set(pos); q = 0
    while q < len(pos):
        a = pos[q]; q += 1
        for i in range(r):
            if ip(a, simple[i]) == -1:
                b = tuple(a[j] + (j == i) for j in range(r))
                if b not in seen: seen.add(b); pos.append(b)
    return A, ip, pos

def sc_fk(r):
    A, ip, pos = roots_E(r)
    assert len(pos) == {6: 36, 7: 63, 8: 120}[r]
    roots = pos + [tuple(-x for x in a) for a in pos]
    idx = {a: k for k, a in enumerate(roots)}; nr = len(roots); dim = nr + r
    adj = [(i, j) for i in range(r) for j in range(i + 1, r) if A[i][j] == -1]
    def eps(a, b):
        e = sum(a[i] * b[i] for i in range(r)) + sum(a[i] * b[j] for (i, j) in adj)
        return -1 if e % 2 else 1
    out = []
    for a in roots:
        ka = idx[a]
        for i in range(r):
            c = ip(tuple(1 if j == i else 0 for j in range(r)), a)
            if c: out.append((nr + i, ka, ka, c)); out.append((ka, nr + i, ka, -c))
        for b in roots:
            s = tuple(x + y for x, y in zip(a, b))
            if s in idx: out.append((ka, idx[b], idx[s], eps(a, b)))
            elif not any(s):
                for i in range(r):
                    if a[i]: out.append((ka, idx[b], nr + i, -a[i]))
    return dim, out

def sc_sp(m):
    n = 2 * m; mats = []
    def E(i, j):
        M = np.zeros((n, n), dtype=np.int64); M[i, j] = 1; return M
    lead = []
    for i in range(m):
        for j in range(m): mats.append(E(i, j) - E(m + j, m + i)); lead.append((i, j))
    for i in range(m):
        for j in range(i, m):
            mats.append(E(i, m + j) + E(j, m + i) if i != j else E(i, m + i)); lead.append((i, m + j))
            mats.append(E(m + i, j) + E(m + j, i) if i != j else E(m + i, i)); lead.append((m + i, j))
    d = len(mats); assert d == m * (2 * m + 1)
    for k, M in enumerate(mats):                      # leading positions: each basis element is the only one nonzero there
        for k2, M2 in enumerate(mats):
            if k2 != k: assert M2[lead[k]] == 0
        assert M[lead[k]] == 1
    out = []
    for a in range(d):
        for b in range(d):
            Z = mats[a] @ mats[b] - mats[b] @ mats[a]
            if not Z.any(): continue
            cf = [int(Z[pos]) for pos in lead]
            back = sum(c * M for c, M in zip(cf, mats))
            assert (back == Z).all(), 'not in span'
            for k, c in enumerate(cf):
                if c: out.append((a, b, k, c))
    return d, out

def algebra(unit, p, seed):
    if unit in ('G2', 'F4'): return _B0_ALGEBRA(unit, p, seed)
    if unit in ('E6', 'E7', 'E8'): return sc_fk(int(unit[1]))
    if unit.startswith('sl'): return B0.sc_sln(int(unit[2:]))
    if unit.startswith('so'): return B3.sc_so(int(unit[2:]))
    if unit.startswith('sp'): return sc_sp(int(unit[2:]) // 2)
    raise SystemExit('unknown unit ' + unit)

def checks(unit, dim, sc_arr, p, rng):
    msgs = []
    rv = lambda: np.array([rng.randrange(p) for _ in range(dim)], dtype=np.int64)
    def br(x, y): return mm(B0.ad_of(x, dim, sc_arr, p), y.reshape(-1, 1), p).reshape(-1)
    for _ in range(3):
        x, y, z = rv(), rv(), rv()
        assert not ((br(x, br(y, z)) + br(y, br(z, x)) + br(z, br(x, y))) % p).any(), 'Jacobi fails'
        assert not ((br(x, y) + br(y, x)) % p).any(), 'not antisymmetric'
    msgs.append('jacobi3')
    if unit in ('E6', 'E7', 'E8'):
        i, j, k, c = sc_arr
        ad = np.zeros((dim, dim, dim), dtype=np.float64); np.add.at(ad, (i, k, j), c.astype(np.float64))  # ad[i][k, j]
        Kil = np.rint(ad.reshape(dim, -1) @ ad.transpose(0, 2, 1).reshape(dim, -1).T).astype(np.int64)    # tr(ad_i ad_j)
        _, pv = rref_block(Kil % p, p); msgs.append('killing_rank=%d' % len(pv))
        assert len(pv) == dim, 'Killing form degenerate'
        _, pv = rref_block(B0.ad_of(rv(), dim, sc_arr, p), p); cent = dim - len(pv)
        assert cent == int(unit[1]), ('centraliser', cent); msgs.append('centraliser=%d' % cent)
    return ','.join(msgs)

def run(unit, g, seed, p, only_check=False):
    assert C.is_prime(p) and p > 2 ** 30
    rng = random.Random(1000003 * seed + 17 * g + 7)
    dim, sc = algebra(unit, p, seed)
    sc_arr = tuple(np.array(col, dtype=np.int64) for col in zip(*sc))
    ck = checks(unit, dim, sc_arr, p, rng)
    if only_check:
        print('CHECK B %s dim=%d %s' % (unit, dim, ck)); return
    X = [np.array([rng.randrange(p) for _ in range(dim)], dtype=np.int64) for _ in range(g)]
    ADs = [B0.ad_of(x, dim, sc_arr, p) for x in X]
    S = Span(dim, p); new = S.add_block(np.array(X)); dims = [S.dim]; L = 1
    while S.dim < dim and L < 60 and len(new):
        L += 1
        Cb = np.vstack([mm(Ad, new.T.copy(), p).T for Ad in ADs])
        new = S.add_block(Cb); dims.append(S.dim)
    W = C.witt_cum(dim, g)
    verdict = 'YES' if dims == W else 'DEF'
    print('RUN B %s g=%d seed=%d p=%d dim=%d dims=%s W=%s verdict=%s checks=%s' % (unit, g, seed, p, dim, ','.join(map(str, dims)), ','.join(map(str, W)), verdict, ck), flush=True)

if __name__ == '__main__':
    run(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), len(sys.argv) > 5 and sys.argv[5] == 'check')
