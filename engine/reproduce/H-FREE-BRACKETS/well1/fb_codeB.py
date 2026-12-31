#!/usr/bin/env python3
"""H-FREE-BRACKETS step 2, code B (independent of code A: different constructions, abstract structure constants, adjoint
action, block elimination).
Algebras: sl_n from the E_ij / H_i structure constants (no matrices), sl2 = <h,e,f>, sl3 likewise, direct sums;
G2 = stabiliser in gl(7) of the 3-form phi = e123 + e145 + e167 + e246 - e257 - e347 - e356;
F4 = {A in gl(27) : A kills the cubic norm N of the Albert algebra and A e = 0}, octonions by Cayley-Dickson doubling of
quaternions, N = x0 y0 z0 - x0 n(a) - y0 n(b) - z0 n(c) + 2 Re((a b) c).
G2 and F4 bases (mod p) are converted to structure constants; then every computation uses ad-matrices only.
Usage: python3 -I fb_codeB.py <unit> <seed> <prime>
Prints 'RUN <unit> seed=.. p=.. dim=.. dims=.. W=.. verdict=YES|DEF checks=...'.
"""
import sys, random
import numpy as np

def isprime(n):
    if n < 2: return False
    i = 2
    while i * i <= n and i < 100000:
        if n % i == 0: return False
        i += 1
    # Miller-Rabin, bases enough for n < 3.3e24
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41):
        x = pow(a, d, n)
        if x == 1 or x == n - 1: continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True

def mm(A, B, p):
    """A @ B mod p, splitting B into 15-bit limbs (entries of A < 2^31, inner dim < 2^17)."""
    B0 = B & 0x7FFF; B1 = (B >> 15) & 0x7FFF; B2 = B >> 30
    r0 = (A @ B0) % p; r1 = (A @ B1) % p; r2 = (A @ B2) % p
    return (r0 + (r1 * 32768) % p + (r2 * ((1 << 30) % p)) % p) % p

def rref_block(C, p):
    """row-reduce C (m x N) mod p by columns; returns (rows, pivot columns)."""
    C = C.copy() % p; m, N = C.shape; r = 0; piv = []
    for c in range(N):
        if r == m: break
        col = C[r:, c]; nz = np.flatnonzero(col)
        if nz.size == 0: continue
        i = r + int(nz[0]); C[[r, i]] = C[[i, r]]
        C[r] = C[r] * pow(int(C[r, c]), p - 2, p) % p
        f = C[:, c].copy(); f[r] = 0
        C = (C - (f[:, None] * C[r][None, :]) % p) % p
        piv.append(c); r += 1
    return C[:r], piv

class Span:
    """span kept in reduced row echelon form; new vectors are added a block at a time."""
    def __init__(s, N, p): s.p = p; s.R = np.zeros((0, N), dtype=np.int64); s.piv = []
    def add_block(s, C):
        p = s.p; C = C % p
        if s.piv: C = (C - mm(C[:, s.piv], s.R, p)) % p
        new, npiv = rref_block(C, p)
        if len(npiv):
            if s.piv: s.R = (s.R - mm(s.R[:, npiv], new, p)) % p
            s.R = np.vstack([s.R, new]); s.piv += npiv
        return new
    @property
    def dim(s): return len(s.piv)

def mobius(n):
    r, q = 1, 2
    while q * q <= n:
        if n % q == 0:
            n //= q
            if n % q == 0: return 0
            r = -r
        q += 1
    return -r if n > 1 else r

def lyndon(g, k): return sum(mobius(k // d) * g ** d for d in range(1, k + 1) if k % d == 0) // k

# ---------- structure constants: list of (i, j, k, c) meaning [b_i, b_j] has c in b_k ----------
def sc_sln(n, off=0):
    idx = {}; t = 0
    for i in range(n):
        for j in range(n):
            if i != j: idx[('E', i, j)] = off + t; t += 1
    for i in range(n - 1): idx[('H', i)] = off + t; t += 1
    def coef_E(k, i, j):  # [H_k, E_ij] = (d_ki - d_k+1,i - d_kj + d_k+1,j) E_ij
        return (k == i) - (k + 1 == i) - (k == j) + (k + 1 == j)
    out = []
    keys = list(idx)
    for A in keys:
        for B in keys:
            a, b = idx[A], idx[B]
            if A[0] == 'E' and B[0] == 'E':
                i, j = A[1], A[2]; k, l = B[1], B[2]
                units = {}   # [E_ij, E_kl] = d_jk E_il - d_li E_kj, as matrix units (r, s) -> coefficient
                if j == k: units[(i, l)] = units.get((i, l), 0) + 1
                if l == i: units[(k, j)] = units.get((k, j), 0) - 1
                terms = {}; dvec = [0] * n
                for (r, s_), c in units.items():
                    if r != s_: terms[idx[('E', r, s_)]] = terms.get(idx[('E', r, s_)], 0) + c
                    else: dvec[r] += c
                assert sum(dvec) == 0
                acc = 0
                for q in range(n - 1):   # traceless diagonal -> H basis: coefficient of H_q = d_0 + ... + d_q
                    acc += dvec[q]
                    if acc: terms[idx[('H', q)]] = terms.get(idx[('H', q)], 0) + acc
                for kk, c in terms.items():
                    if c: out.append((a, b, kk, c))
            elif A[0] == 'H' and B[0] == 'E':
                c = coef_E(A[1], B[1], B[2])
                if c: out.append((a, b, b, c))
            elif A[0] == 'E' and B[0] == 'H':
                c = coef_E(B[1], A[1], A[2])
                if c: out.append((a, b, a, -c))
    return t, out

def sc_sl2(off=0):
    h, e, f = off, off + 1, off + 2
    return 3, [(h, e, e, 2), (e, h, e, -2), (h, f, f, -2), (f, h, f, 2), (e, f, h, 1), (f, e, h, -1)]

def sc_from_matrices(Bs, p):
    """structure constants (mod p) of the span of the matrices Bs (assumed closed)."""
    d = len(Bs); n = Bs[0].shape[0]
    M = np.array([b.reshape(-1) for b in Bs], dtype=np.int64) % p
    _, piv = rref_block(M.T.copy(), p)  # piv: rows of M.T = matrix positions with full rank
    # choose d positions where the d x d submatrix is invertible
    T = M.T.copy()
    R, pv = rref_block(T, p)
    # positions: use rref of M (d x n^2) to find pivot columns
    Rm, pos = rref_block(M, p)
    assert len(pos) == d
    S = M[:, pos]  # d x d, invertible
    # inverse of S mod p via rref of [S^T | I]
    aug = np.hstack([S.T % p, np.eye(d, dtype=np.int64)])
    Ra, pa = rref_block(aug, p); assert pa == list(range(d))
    Sinv_T = Ra[:, d:]  # (S^T)^{-1}
    out = []
    for i in range(d):
        for j in range(d):
            Z = (mm(Bs[i], Bs[j], p) - mm(Bs[j], Bs[i], p)) % p
            z = Z.reshape(-1)[pos]          # z = coeffs @ S  -> coeffs = z @ S^{-1} ; S^T coeffs^T = z^T
            cf = mm(Sinv_T, z.reshape(-1, 1), p).reshape(-1)
            # check closure
            back = mm(cf.reshape(1, -1), M, p).reshape(-1)
            assert (back == Z.reshape(-1)).all(), 'span not closed'
            for k in np.flatnonzero(cf): out.append((i, j, int(k), int(cf[k])))
    return d, out

def kernel(M, p, seed):
    m, N = M.shape
    if m > N + 30:
        rng = np.random.default_rng(seed)
        R = rng.integers(0, 1 << 10, size=(N + 30, m), dtype=np.int64)
        Mc = np.zeros((N + 30, N), dtype=np.int64)
        for j in range(N):
            rows = np.flatnonzero(M[:, j])
            if rows.size: Mc[:, j] = (R[:, rows] @ (M[rows, j] % p)) % p
        M = Mc
    Rr, piv = rref_block(M % p, p)
    free = [c for c in range(N) if c not in set(piv)]
    K = []
    for f in free:
        v = np.zeros(N, dtype=np.int64); v[f] = 1
        for i, c in enumerate(piv): v[c] = (-Rr[i, f]) % p
        K.append(v)
    return K

def g2_matrices(p, seed):
    phi = {(1,2,3): 1, (1,4,5): 1, (1,6,7): 1, (2,4,6): 1, (2,5,7): -1, (3,4,7): -1, (3,5,6): -1}
    from itertools import permutations
    F = np.zeros((7, 7, 7), dtype=np.int64)
    for (a, b, c), s in phi.items():
        for perm in permutations(range(3)):
            t = [(a, b, c)[q] - 1 for q in perm]
            sign = 1
            pl = list(perm)
            for x in range(3):
                for y in range(x + 1, 3):
                    if pl[x] > pl[y]: sign = -sign
            F[t[0], t[1], t[2]] = s * sign
    rows = []
    for u in range(7):
        for v in range(u + 1, 7):
            for w in range(v + 1, 7):
                row = np.zeros((7, 7), dtype=np.int64)  # unknown A[x, y]: A e_y = sum_x A[x,y] e_x
                # (A.phi)(e_u,e_v,e_w) = -sum_x (A[x,u] F[x,v,w] + A[x,v] F[u,x,w] + A[x,w] F[u,v,x])
                row[:, u] += F[:, v, w]; row[:, v] += F[u, :, w]; row[:, w] += F[u, v, :]
                rows.append(row.reshape(-1))
    K = kernel(np.array(rows, dtype=np.int64), p, seed)
    return [k.reshape(7, 7) for k in K]

def quat_mul(x, y):
    a1, b1, c1, d1 = x; a2, b2, c2, d2 = y
    return (a1*a2 - b1*b2 - c1*c2 - d1*d2, a1*b2 + b1*a2 + c1*d2 - d1*c2,
            a1*c2 - b1*d2 + c1*a2 + d1*b2, a1*d2 + b1*c2 - c1*b2 + d1*a2)
def quat_conj(x): return (x[0], -x[1], -x[2], -x[3])
def oct_mul(x, y):
    a, b = x[:4], x[4:]; c, d = y[:4], y[4:]
    # Cayley-Dickson: (a,b)(c,d) = (ac - d* b, d a + b c*)
    l = tuple(u - v for u, v in zip(quat_mul(a, c), quat_mul(quat_conj(d), b)))
    r = tuple(u + v for u, v in zip(quat_mul(d, a), quat_mul(b, quat_conj(c))))
    return l + r

def f4_matrices(p, seed):
    # coordinates: 0 x0, 1 y0, 2 z0, 3..10 a, 11..18 b, 19..26 c
    N = {}
    def addm(mon, c):
        mon = tuple(sorted(mon)); N[mon] = N.get(mon, 0) + c
    addm((0, 1, 2), 1)
    for (diag, base) in ((0, 3), (1, 11), (2, 19)):
        for o in range(8): addm((diag, base + o, base + o), -1)
    E = [tuple(1 if q == o else 0 for q in range(8)) for o in range(8)]
    for i in range(8):
        for j in range(8):
            ab = oct_mul(E[i], E[j])
            for k in range(8):
                re = oct_mul(ab, E[k])[0]
                if re: addm((3 + i, 11 + j, 19 + k), 2 * re)
    N = {m: c for m, c in N.items() if c}
    rows = {}
    for mon, c in N.items():
        for pos in range(3):
            a = mon[pos]; rest = mon[:pos] + mon[pos + 1:]
            for dd in range(27):
                key = tuple(sorted(rest + (dd,)))
                rows.setdefault(key, {})
                rows[key][(a, dd)] = rows[key].get((a, dd), 0) + c   # coefficient of A[a, dd] (A e_dd = sum_a A[a,dd] e_a)
    R = []
    for key, dct in rows.items():
        row = np.zeros(729, dtype=np.int64)
        for (a, dd), c in dct.items(): row[a * 27 + dd] += c
        if row.any(): R.append(row)
    for a in range(27):  # A e = 0, e = (1,1,1,0..0)
        row = np.zeros(729, dtype=np.int64)
        for dd in range(3): row[a * 27 + dd] = 1
        R.append(row)
    K = kernel(np.array(R, dtype=np.int64), p, seed)
    return [k.reshape(27, 27) for k in K]

def algebra(unit, p, seed):
    if unit == 'G2': return sc_from_matrices([k % p for k in g2_matrices(p, seed)], p)
    if unit == 'F4': return sc_from_matrices([k % p for k in f4_matrices(p, seed)], p)
    if unit.startswith('sl2x'):
        rest = unit[4:]; plus3 = rest.endswith('+sl3'); m = int(rest.split('+')[0])
        out = []; off = 0
        for _ in range(m):
            d, s = sc_sl2(off); out += s; off += d
        if plus3:
            d, s = sc_sln(3, off); out += s; off += d
        return off, out
    if unit.startswith('sl'): return sc_sln(int(unit[2:]))
    raise SystemExit('unknown unit')

def ad_tensor(dim, sc, p):
    """C[i] = ad(b_i) as dim x dim matrix (column j = [b_i, b_j])."""
    C = np.zeros((dim, dim, dim), dtype=np.int64) if dim <= 120 else None
    return C

def ad_of(x, dim, sc_arr, p):
    """ad(x) = sum_i x_i ad(b_i); sc_arr columns i, j, k, c."""
    A = np.zeros((dim, dim), dtype=np.int64)
    i, j, k, c = sc_arr
    vals = (x[i] * (c % p)) % p
    np.add.at(A, (k, j), vals)
    return A % p

def checks(dim, sc_arr, p, rng, unit):
    msgs = []
    # Jacobi on 3 random triples
    def br(x, y): return mm(ad_of(x, dim, sc_arr, p), y.reshape(-1, 1), p).reshape(-1)
    for _ in range(3):
        x, y, z = [np.array([rng.randrange(p) for _ in range(dim)], dtype=np.int64) for _ in range(3)]
        J = (br(x, br(y, z)) + br(y, br(z, x)) + br(z, br(x, y))) % p
        assert not J.any(), 'Jacobi fails'
    msgs.append('jacobi')
    if unit in ('G2', 'F4'):
        ads = [ad_of(np.eye(dim, dtype=np.int64)[i], dim, sc_arr, p) for i in range(dim)]
        Kil = np.array([[int(np.trace(mm(ads[i], ads[j], p)) % p) for j in range(dim)] for i in range(dim)], dtype=np.int64)
        _, pv = rref_block(Kil, p); msgs.append('killing_rank=%d' % len(pv))
        x = np.array([rng.randrange(p) for _ in range(dim)], dtype=np.int64)
        _, pv = rref_block(ad_of(x, dim, sc_arr, p), p); msgs.append('centraliser=%d' % (dim - len(pv)))
    return ','.join(msgs)

def run(unit, seed, p, g=2):
    assert isprime(p) and p > 2 ** 30
    rng = random.Random(1000003 * seed + 7)
    dim, sc = algebra(unit, p, seed)
    sc_arr = tuple(np.array(col, dtype=np.int64) for col in zip(*sc))
    ck = checks(dim, sc_arr, p, rng, unit)
    X = [np.array([rng.randrange(p) for _ in range(dim)], dtype=np.int64) for _ in range(g)]
    ADs = [ad_of(x, dim, sc_arr, p) for x in X]
    S = Span(dim, p)
    new = S.add_block(np.array(X))
    dims = [S.dim]; W = [min(dim, g)]; cum = g; L = 1
    while S.dim < dim and L < 40 and len(new):
        L += 1; cum += lyndon(g, L); W.append(min(dim, cum))
        C = np.vstack([mm(A, new.T.copy(), p).T for A in ADs])
        new = S.add_block(C); dims.append(S.dim)
    verdict = 'YES' if dims == W else 'DEF'
    print('RUN %s seed=%d p=%d dim=%d dims=%s W=%s verdict=%s checks=%s' % (unit, seed, p, dim, ','.join(map(str, dims)), ','.join(map(str, W)), verdict, ck), flush=True)

if __name__ == '__main__':
    run(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]))
