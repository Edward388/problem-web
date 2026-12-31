#!/usr/bin/env python3
"""H-FREE-BRACKETS step 2, code A (matrix realisations, matrix commutators).
Algebras: sl_n (random traceless matrices), G2 = Der(octonions) in gl(8) (octonions from the Fano-plane table),
F4 = Der(Albert algebra) in gl(27), sl2^m and sl2^m + sl3 as block-diagonal matrices.
Computes cumulative dim V_L of right-nested brackets of g = 2 random points, exactly mod p (incremental RREF).
Usage: python3 -I fb_codeA.py <unit> <seed> <prime>   unit in G2, F4, sl<n>, sl2x<m>, sl2x<m>+sl3
Prints 'RUN <unit> seed=<s> p=<p> dims=<comma list> W=<comma list> verdict=<YES|DEF>'.
Each X is a random F_p point of the Z-form (integer basis), so a rank r found mod p is a certified lower bound for the generic
rank over C (some r x r integer minor is nonzero); W_L is a theorem upper bound.
"""
import sys, random
import numpy as np

def is_prime(n):
    if n < 2: return False
    for q in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % q == 0: return n == q
    d, s = n-1, 0
    while d % 2 == 0: d//=2; s+=1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):
        x = pow(a,d,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True

def mulmod(A, B, p):
    """(A @ B) mod p for int64 arrays with entries in [0,p), p < 2^31, inner dim <= 2^20."""
    lo = A & 0xFFFF; hi = A >> 16
    r = (lo @ B) % p
    r2 = (hi @ B) % p
    return (r + (r2 * 65536) % p) % p

class Ech:
    def __init__(s, N, p):
        s.p = p; s.N = N; s.R = np.zeros((0, N), dtype=np.int64); s.piv = []
    def add(s, v):
        p = s.p
        v = v % p
        if s.piv:
            c = v[s.piv].reshape(1, -1)
            v = (v - mulmod(c, s.R, p)[0]) % p
        nz = np.flatnonzero(v)
        if nz.size == 0: return False
        j = int(nz[0]); inv = pow(int(v[j]), p-2, p)
        v = (v * inv) % p
        if s.piv:
            col = s.R[:, j].copy()
            s.R = (s.R - (col[:, None] * v[None, :]) % p) % p
        s.R = np.vstack([s.R, v[None, :]]); s.piv.append(j)
        return True
    @property
    def rank(s): return len(s.piv)

def mu(n):
    m, q = 1, 2
    while q*q <= n:
        if n % q == 0:
            n //= q
            if n % q == 0: return 0
            m = -m
        q += 1
    return -m if n > 1 else m

def witt(g, k): return sum(mu(d)*g**(k//d) for d in range(1,k+1) if k % d == 0)//k

def comm(A, B, p): return (mulmod(A, B, p) - mulmod(B, A, p)) % p

def kernel_modp(M, p):
    """basis of the right kernel of integer matrix M mod p (rows of returned array)."""
    M = M % p; m, n = M.shape
    M = M.copy(); piv = []; r = 0
    for c in range(n):
        if r >= m: break
        nz = np.flatnonzero(M[r:, c])
        if nz.size == 0: continue
        i = r + int(nz[0])
        if i != r: M[[r, i]] = M[[i, r]]
        M[r] = (M[r] * pow(int(M[r, c]), p-2, p)) % p
        col = M[:, c].copy(); col[r] = 0
        M = (M - (col[:, None] * M[r][None, :]) % p) % p
        piv.append(c); r += 1
    free = [c for c in range(n) if c not in set(piv)]
    K = []
    for f in free:
        v = np.zeros(n, dtype=np.int64); v[f] = 1
        for i, c in enumerate(piv): v[c] = (-M[i, f]) % p
        K.append(v)
    return np.array(K, dtype=np.int64)

def compress(M, p, rng, extra=40):
    """random small-integer row combination R M, computed column by column over the nonzero rows (M is sparse).
    ker(R M) contains ker(M); equality is certified afterwards by the kernel dimension (known lower bound)."""
    m, n = M.shape
    nr = min(m, n + extra)
    R = np.random.default_rng(rng.randrange(1 << 30)).integers(0, 1 << 12, size=(nr, m), dtype=np.int64)
    out = np.zeros((nr, n), dtype=np.int64)
    for j in range(n):
        rows = np.flatnonzero(M[:, j])
        if rows.size: out[:, j] = (R[:, rows] @ M[rows, j]) % p
    return out % p

# ---- octonions, Fano-plane table: e_i e_j = e_k for (i,j,k) in TRIPLES (cyclic), e_i^2 = -1, e_0 = 1
TRIPLES = [(1,2,4),(2,3,5),(3,4,6),(4,5,7),(5,6,1),(6,7,2),(7,1,3)]
def oct_table():
    T = np.zeros((8,8,8), dtype=np.int64)  # e_a e_b = sum_c T[a,b,c] e_c
    for a in range(8):
        T[0,a,a] = 1; T[a,0,a] = 1
    for a in range(1,8): T[a,a,0] = -1
    for (i,j,k) in TRIPLES:
        for (a,b,c) in ((i,j,k),(j,k,i),(k,i,j)):
            T[a,b,c] = 1; T[b,a,c] = -1
    return T

def der_algebra(T, p, rng):
    """derivations of the algebra with structure constants T (e_a e_b = sum_c T[a,b,c] e_c), as matrices D (D e_a = sum_d D[d,a] e_d)."""
    n = T.shape[0]
    rows = []
    comm_alg = bool((T == T.transpose(1, 0, 2)).all())
    for a in range(n):
        for b in range(a if comm_alg else 0, n):
            for e in range(n):
                row = np.zeros((n, n), dtype=np.int64)
                # sum_c T[a,b,c] D[e,c] - sum_d D[d,a] T[d,b,e] - sum_d D[d,b] T[a,d,e]
                row[e, :] += T[a, b, :]
                row[:, a] -= T[:, b, e]
                row[:, b] -= T[a, :, e]
                if row.any(): rows.append(row.reshape(-1))
    M = np.array(rows, dtype=np.int64)
    if M.shape[0] > n*n + 40: M = compress(M, p, rng)
    K = kernel_modp(M, p)
    return [k.reshape(n, n) for k in K]

def albert_table():
    """Albert algebra: 3x3 Hermitian octonion matrices, product X o Y = XY + YX (factor 2 irrelevant for derivations).
    Basis: E1,E2,E3 (diagonal), then for (i,j) in ((0,1),(0,2),(1,2)) and o = 0..7: entry (i,j) = e_o, (j,i) = conj(e_o)."""
    O = oct_table()
    def conj(v):
        w = -v.copy(); w[0] = v[0]; return w
    def omul(u, v): return np.einsum('a,b,abc->c', u, v, O)
    # an element is a 3x3 array of octonion vectors (3,3,8)
    basis = []
    for i in range(3):
        X = np.zeros((3,3,8), dtype=np.int64); X[i,i,0] = 1; basis.append(X)
    for (i,j) in ((0,1),(0,2),(1,2)):
        for o in range(8):
            X = np.zeros((3,3,8), dtype=np.int64); u = np.zeros(8, dtype=np.int64); u[o] = 1
            X[i,j] = u; X[j,i] = conj(u); basis.append(X)
    def mm(X, Y):
        Z = np.zeros((3,3,8), dtype=np.int64)
        for i in range(3):
            for j in range(3):
                for k in range(3): Z[i,j] += omul(X[i,k], Y[k,j])
        return Z
    def coords(Z):
        c = np.zeros(27, dtype=np.int64)
        for i in range(3):
            assert all(Z[i,i,1:] == 0); c[i] = Z[i,i,0]
        idx = 3
        for (i,j) in ((0,1),(0,2),(1,2)):
            assert all(Z[j,i] == conj(Z[i,j]))
            c[idx:idx+8] = Z[i,j]; idx += 8
        return c
    T = np.zeros((27,27,27), dtype=np.int64)
    for a in range(27):
        for b in range(27):
            T[a,b] = coords(mm(basis[a], basis[b]) + mm(basis[b], basis[a]))
    return T

def build(unit, p, rng):
    """returns (n, dim, sampler) where sampler() gives a random element as an n x n int64 matrix mod p."""
    if unit == 'G2':
        K = der_algebra(oct_table(), p, rng); n = 8
    elif unit == 'F4':
        K = der_algebra(albert_table(), p, rng); n = 27
    elif unit.startswith('sl2x'):
        rest = unit[4:]; plus3 = rest.endswith('+sl3'); m = int(rest.split('+')[0])
        n = 2*m + (3 if plus3 else 0); K = []
        for b in range(m):
            for (i,j,s) in ((0,0,1),(0,1,1),(1,0,1)):
                E = np.zeros((n,n), dtype=np.int64); E[2*b+i, 2*b+j] = 1
                if (i,j) == (0,0): E[2*b+1, 2*b+1] = p-1
                K.append(E)
        if plus3:
            o = 2*m
            for i in range(3):
                for j in range(3):
                    if i != j:
                        E = np.zeros((n,n), dtype=np.int64); E[o+i,o+j] = 1; K.append(E)
            for i in range(2):
                E = np.zeros((n,n), dtype=np.int64); E[o+i,o+i] = 1; E[o+i+1,o+i+1] = p-1; K.append(E)
    elif unit.startswith('sl'):
        n = int(unit[2:]); dim = n*n-1
        def samp():
            A = np.array([[rng.randrange(p) for _ in range(n)] for _ in range(n)], dtype=np.int64)
            A[n-1,n-1] = (A[n-1,n-1] - int(np.trace(A) % p)) % p
            return A
        return n, dim, samp
    else:
        raise SystemExit('unknown unit ' + unit)
    K = [k % p for k in K]; dim = len(K)
    def samp():
        A = np.zeros((n,n), dtype=np.int64)
        for k in K: A = (A + rng.randrange(p) * k) % p
        return A
    return n, dim, samp

def check_algebra(unit, n, dim, samp, p):
    """closure under bracket and (for G2/F4) rank via the centraliser of a random element (G2: 2, F4: 4)."""
    E = Ech(n*n, p); B = [samp() for _ in range(dim + 3)]
    basis = [b for b in B if E.add(b.reshape(-1))]
    assert E.rank == dim, ('span', E.rank, dim)
    for _ in range(3):
        c = comm(samp(), samp(), p)
        assert not Ech.add(copy_ech(E), c.reshape(-1)), 'not closed'
    if unit in ('G2', 'F4'):
        x = samp()
        img = Ech(n*n, p)
        for b in basis: img.add(comm(x, b, p).reshape(-1))
        return dim - img.rank  # dimension of the centraliser of x
    return None

def copy_ech(E):
    F = Ech(E.N, E.p); F.R = E.R.copy(); F.piv = list(E.piv); return F

def run(unit, seed, p, g=2):
    assert is_prime(p) and p > 2**30
    rng = random.Random(seed)
    n, dim, samp = build(unit, p, rng)
    cent = check_algebra(unit, n, dim, samp, p)
    X = [samp() for _ in range(g)]
    E = Ech(n*n, p); new = []
    for x in X:
        if E.add(x.reshape(-1)): new.append(x)
    dims = [E.rank]; W = [min(dim, g)]; cum = g; L = 1
    while E.rank < dim and L < 40:
        L += 1; cum += witt(g, L); W.append(min(dim, cum))
        nxt = []
        for x in X:
            for u in new:
                c = comm(x, u, p)
                if E.add(c.reshape(-1)): nxt.append(c)
        new = nxt; dims.append(E.rank)
        if not new: break
    verdict = 'YES' if dims == W else 'DEF'
    extra = '' if cent is None else ' centraliser=%d' % cent
    print('RUN %s seed=%d p=%d dim=%d dims=%s W=%s verdict=%s%s' % (unit, seed, p, dim, ','.join(map(str, dims)), ','.join(map(str, W)), verdict, extra), flush=True)
    return dims, W

if __name__ == '__main__':
    run(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]))
