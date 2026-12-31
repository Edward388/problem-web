#!/usr/bin/env python3
"""H-FREE-BRACKETS: reproduce the certified small cases (Python 3 standard library only).

Question. For a simple complex Lie algebra g and g >= 2 generic elements x_1..x_g, let
U_1 = span{x_i}, U_k = span [U_1, U_{k-1}] and V_L = U_1 + ... + U_L. Is dim V_L = W_L for every L, where
W_L = min(dim g, a_1 + ... + a_L) and a_k = (1/k) sum_{d|k} mu(d) g^(k/d) (Witt numbers, numbers of Lyndon words)?

What this script does. For each algebra it draws g random points over F_p (p a prime > 2^30) of an integer
parametrisation of the algebra, computes dim V_L for L = 1, 2, ... by exact row reduction mod p, and compares with W_L.

Certificate rule. Every element used is an integer polynomial in random parameters, so a rank r found mod p means that
some r x r integer minor is a nonzero polynomial; hence the rank over C at a generic point is >= r. The upper bound
dim V_L <= W_L is a theorem (V_L is the image of the degree <= L part of the free Lie algebra on g generators).
So "verdict=YES" (dims equal W_L at every L) certifies the equality for generic points over C.
A deficiency at one random point ("verdict=DEF") is NOT a counterexample; it only means this point did not certify.

Algebras: sl_n (traceless matrices), so_n (skew matrices), sp_2m (Hamiltonian matrices), G2 = Der(octonions) in gl(8)
(elements D_{a,b} = [L_a,L_b] + [L_a,R_b] + [R_a,R_b], Schafer), F4 = Der(Albert algebra) in gl(27) (inner derivations
[L_a, L_b] of the Jordan product X o Y = XY + YX on 3 x 3 Hermitian octonion matrices). Sanity checks: the derivation
identity on random elements, the dimension of the span of samples (G2: 14, F4: 52), the dimension of the centraliser of
a random element (= rank: G2 2, F4 4). Positive control (not part of the question): sl2 + sl2 + sl2, which must show a
deficiency at L = 4 (parity obstruction; semisimple algebras are outside the question).

Usage: python3 -I free_brackets.py [UNITS] [--seed S] [--prime P]
  UNITS: comma list from sl<n>, so<n>, sp<2m>, G2, F4, sl2x3 (control), each optionally with :g (number of generators),
  e.g. sl5:3. Default: the head list (see README.md). Prints one RUN line per unit and a three-way count.
"""
import sys, random

def is_prime(n):
    if n < 2: return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0: return n == q
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True

def mu(n):
    m, q = 1, 2
    while q * q <= n:
        if n % q == 0:
            n //= q
            if n % q == 0: return 0
            m = -m
        q += 1
    return -m if n > 1 else m

def witt(g, k): return sum(mu(d) * g ** (k // d) for d in range(1, k + 1) if k % d == 0) // k

# ---------- matrices mod p (lists of lists)
def mm(A, B, p):
    n = len(A); Bt = list(zip(*B))
    return [[sum(a * b for a, b in zip(row, col)) % p for col in Bt] for row in A]
def comm(A, B, p):
    X = mm(A, B, p); Y = mm(B, A, p)
    return [[(x - y) % p for x, y in zip(r, s)] for r, s in zip(X, Y)]
def add(A, B, p): return [[(x + y) % p for x, y in zip(r, s)] for r, s in zip(A, B)]
def flat(A): return [x for r in A for x in r]

class Ech:
    """incremental reduced row echelon form mod p"""
    def __init__(s, p): s.p = p; s.rows = {}
    def reduce(s, v):
        p = s.p; v = [x % p for x in v]
        for piv, r in s.rows.items():
            c = v[piv]
            if c: v = [(a - c * b) % p for a, b in zip(v, r)]
        return v
    def add(s, v):
        p = s.p; v = s.reduce(v)
        for i, x in enumerate(v):
            if x:
                inv = pow(x, p - 2, p); v = [(a * inv) % p for a in v]
                for piv in list(s.rows):
                    r = s.rows[piv]; c = r[i]
                    if c: s.rows[piv] = [(a - c * b) % p for a, b in zip(r, v)]
                s.rows[i] = v; return True
        return False
    @property
    def rank(s): return len(s.rows)

# ---------- classical algebras
def sampler_sl(n, rng, p):
    def f():
        A = [[rng.randrange(p) for _ in range(n)] for _ in range(n)]
        t = sum(A[i][i] for i in range(n)) % p; A[n - 1][n - 1] = (A[n - 1][n - 1] - t) % p
        return A
    return n, n * n - 1, f

def sampler_so(n, rng, p):
    def f():
        A = [[0] * n for _ in range(n)]
        for i in range(n):
            for j in range(i + 1, n):
                x = rng.randrange(p); A[i][j] = x; A[j][i] = (-x) % p
        return A
    return n, n * (n - 1) // 2, f

def sampler_sp(m, rng, p):
    n = 2 * m
    def f():
        a = [[rng.randrange(p) for _ in range(m)] for _ in range(m)]
        def sym():
            s = [[0] * m for _ in range(m)]
            for i in range(m):
                for j in range(i, m):
                    x = rng.randrange(p); s[i][j] = x; s[j][i] = x
            return s
        b = sym(); c = sym(); A = [[0] * n for _ in range(n)]
        for i in range(m):
            for j in range(m):
                A[i][j] = a[i][j]; A[i][m + j] = b[i][j]; A[m + i][j] = c[i][j]; A[m + i][m + j] = (-a[j][i]) % p
        return A
    return n, m * (2 * m + 1), f

def sampler_sl2cubed(rng, p):
    # control: sl2 + sl2 + sl2 as block-diagonal 6 x 6 traceless blocks
    def f():
        A = [[0] * 6 for _ in range(6)]
        for b in range(3):
            x, y, z = rng.randrange(p), rng.randrange(p), rng.randrange(p)
            A[2 * b][2 * b] = x; A[2 * b + 1][2 * b + 1] = (-x) % p; A[2 * b][2 * b + 1] = y; A[2 * b + 1][2 * b] = z
        return A
    return 6, 9, f

# ---------- octonions (Fano-plane table, e_i e_j = e_k cyclically for the triples) and G2
TRIPLES = [(1, 2, 4), (2, 3, 5), (3, 4, 6), (4, 5, 7), (5, 6, 1), (6, 7, 2), (7, 1, 3)]
def oct_table():
    T = {}
    for a in range(8):
        T[(0, a)] = (a, 1); T[(a, 0)] = (a, 1)
    for a in range(1, 8): T[(a, a)] = (0, -1)
    for (i, j, k) in TRIPLES:
        for (a, b, c) in ((i, j, k), (j, k, i), (k, i, j)):
            T[(a, b)] = (c, 1); T[(b, a)] = (c, -1)
    return T
OT = oct_table()
def omul(u, v, p):
    w = [0] * 8
    for a in range(8):
        if u[a]:
            for b in range(8):
                if v[b]:
                    c, s = OT[(a, b)]; w[c] = (w[c] + s * u[a] * v[b]) % p
    return w
def oconj(u, p): return [u[0]] + [(-x) % p for x in u[1:]]
def unit(i, n): v = [0] * n; v[i] = 1; return v

def mat_of(fun, n, p):
    """matrix of a linear map given on basis vectors (column j = fun(e_j))"""
    cols = [fun(unit(j, n)) for j in range(n)]
    return [[cols[j][i] % p for j in range(n)] for i in range(n)]

def sampler_G2(rng, p, k=4):
    def f():
        D = [[0] * 8 for _ in range(8)]
        for _ in range(k):
            a = [rng.randrange(p) for _ in range(8)]; b = [rng.randrange(p) for _ in range(8)]
            La = mat_of(lambda x: omul(a, x, p), 8, p); Lb = mat_of(lambda x: omul(b, x, p), 8, p)
            Ra = mat_of(lambda x: omul(x, a, p), 8, p); Rb = mat_of(lambda x: omul(x, b, p), 8, p)
            D = add(D, add(add(comm(La, Lb, p), comm(La, Rb, p), p), comm(Ra, Rb, p), p), p)
        return D
    return 8, 14, f

def apply(M, v, p): return [sum(a * b for a, b in zip(row, v)) % p for row in M]

def check_der_oct(D, rng, p):
    x = [rng.randrange(p) for _ in range(8)]; y = [rng.randrange(p) for _ in range(8)]
    lhs = apply(D, omul(x, y, p), p)
    rhs = [(s + t) % p for s, t in zip(omul(apply(D, x, p), y, p), omul(x, apply(D, y, p), p))]
    return lhs == rhs

# ---------- Albert algebra (27-dim) and F4
PAIRS = ((0, 1), (0, 2), (1, 2))
def alb_to_mat(v, p):
    """coordinates (3 diagonal + 3 x 8 off-diagonal) -> 3 x 3 Hermitian octonion matrix"""
    X = [[[0] * 8 for _ in range(3)] for _ in range(3)]
    for i in range(3): X[i][i][0] = v[i] % p
    idx = 3
    for (i, j) in PAIRS:
        u = [x % p for x in v[idx:idx + 8]]; X[i][j] = u; X[j][i] = oconj(u, p); idx += 8
    return X
def mat_to_alb(X, p):
    v = [X[i][i][0] % p for i in range(3)]
    for (i, j) in PAIRS: v += [x % p for x in X[i][j]]
    return v
def omatmul(X, Y, p):
    Z = [[[0] * 8 for _ in range(3)] for _ in range(3)]
    for i in range(3):
        for j in range(3):
            acc = [0] * 8
            for k in range(3):
                acc = [(s + t) % p for s, t in zip(acc, omul(X[i][k], Y[k][j], p))]
            Z[i][j] = acc
    return Z
def jordan(a, b, p):
    A = alb_to_mat(a, p); B = alb_to_mat(b, p)
    S = omatmul(A, B, p); T = omatmul(B, A, p)
    Z = [[[(s + t) % p for s, t in zip(S[i][j], T[i][j])] for j in range(3)] for i in range(3)]
    return mat_to_alb(Z, p)

def sampler_F4(rng, p, k=4):
    def f():
        D = [[0] * 27 for _ in range(27)]
        for _ in range(k):
            a = [rng.randrange(p) for _ in range(27)]; b = [rng.randrange(p) for _ in range(27)]
            La = mat_of(lambda x: jordan(a, x, p), 27, p); Lb = mat_of(lambda x: jordan(b, x, p), 27, p)
            D = add(D, comm(La, Lb, p), p)
        return D
    return 27, 52, f

def check_der_alb(D, rng, p):
    x = [rng.randrange(p) for _ in range(27)]; y = [rng.randrange(p) for _ in range(27)]
    lhs = apply(D, jordan(x, y, p), p)
    rhs = [(s + t) % p for s, t in zip(jordan(apply(D, x, p), y, p), jordan(x, apply(D, y, p), p))]
    return lhs == rhs

# ---------- driver
def build(u, rng, p):
    if u == 'G2': return sampler_G2(rng, p)
    if u == 'F4': return sampler_F4(rng, p)
    if u == 'sl2x3': return sampler_sl2cubed(rng, p)
    if u.startswith('sl'): return sampler_sl(int(u[2:]), rng, p)
    if u.startswith('so'): return sampler_so(int(u[2:]), rng, p)
    if u.startswith('sp'):
        n = int(u[2:]); assert n % 2 == 0; return sampler_sp(n // 2, rng, p)
    raise SystemExit('unknown unit ' + u)

def sanity(u, n, dim, samp, rng, p):
    """span of samples has the stated dimension; for G2 / F4 also derivation identity and centraliser dimension."""
    E = Ech(p); basis = []
    tries = 0
    while E.rank < dim and tries < dim + 10:
        s = samp(); tries += 1
        if u == 'G2': assert check_der_oct(s, rng, p), 'G2 sample is not a derivation'
        if u == 'F4': assert check_der_alb(s, rng, p), 'F4 sample is not a derivation'
        if E.add(flat(s)): basis.append(s)
    assert E.rank == dim, ('span of samples', E.rank, 'expected', dim)
    extra = samp()
    assert not Ech.add(copy(E), flat(extra)), 'a further sample left the span'
    note = ''
    if u in ('G2', 'F4'):
        x = samp(); img = Ech(p)
        for b in basis: img.add(flat(comm(x, b, p)))
        cent = dim - img.rank; want = 2 if u == 'G2' else 4
        assert cent == want, ('centraliser', cent, 'expected', want)
        note = ' rank_check=%d' % cent
    return note

def copy(E):
    F = Ech(E.p); F.rows = {k: v[:] for k, v in E.rows.items()}; return F

def run(u, g, seed, p):
    rng = random.Random('%s/%d/%d/%d' % (u, g, seed, p))
    n, dim, samp = build(u, rng, p)
    note = sanity(u, n, dim, samp, rng, p)
    X = [samp() for _ in range(g)]
    E = Ech(p); new = []
    for x in X:
        if E.add(flat(x)): new.append(x)
    dims = [E.rank]; W = [min(dim, g)]; cum = g; L = 1
    while E.rank < dim and L < 40:
        L += 1; cum += witt(g, L); W.append(min(dim, cum))
        nxt = []
        for x in X:
            for v in new:
                c = comm(x, v, p)
                if E.add(flat(c)): nxt.append(c)
        new = nxt; dims.append(E.rank)
        if not new: break
    while len(W) < len(dims): W.append(W[-1])
    verdict = 'YES' if dims == W else 'DEF'
    print('RUN %s g=%d seed=%d p=%d dim=%d dims=%s W=%s verdict=%s%s' % (
        u, g, seed, p, dim, ','.join(map(str, dims)), ','.join(map(str, W)), verdict, note), flush=True)
    return verdict

HEAD = (['sl%d' % n for n in range(3, 11)] + ['so5'] + ['so%d' % n for n in range(7, 13)]
        + ['sp4', 'sp6', 'sp8', 'G2', 'F4'])
G3 = ['sl%d:3' % n for n in range(3, 8)]

def main(argv):
    seed, p, units = 1, 2147483647, None
    i = 0
    while i < len(argv):
        a = argv[i]
        if a == '--seed': seed = int(argv[i + 1]); i += 2
        elif a == '--prime': p = int(argv[i + 1]); i += 2
        else: units = a.split(','); i += 1
    assert is_prime(p) and p > 2 ** 30, 'need a prime above 2^30'
    if units is None: units = HEAD + G3 + ['sl2x3']
    yes = und = 0; control = None
    for item in units:
        u, _, gs = item.partition(':'); g = int(gs) if gs else 2
        v = run(u, g, seed, p)
        if u == 'sl2x3': control = v; continue
        if v == 'YES': yes += 1
        else: und += 1
    print('COUNT simple algebras: yes %d / no 0 / undecided %d (a deficiency at one random point is undecided, never "no")' % (yes, und))
    if control is not None:
        print('CONTROL sl2+sl2+sl2 (semisimple, outside the question): %s (expected DEF at L = 4)' % control)

if __name__ == '__main__':
    main(sys.argv[1:])
