# codeB_mod.py -- code B (pure Python, exact arithmetic mod primes) for all-pairs coprimality of
# Liu-Wei's A_n = S_n(z; 1/2) (Umemura PIII, CLL (1.5) recurrence, CLL indexing S_{-1} = S_0 = 1, S_1 = z + mu).
# Usage: python3 -I codeB_mod.py N0 N1   -> rows n = N0..N1, each row checks pairs (j, n), 1 <= j < n.
# Certificate: S_n has coefficients in Z[1/2] and is monic (checked: leading coeff 1 mod p at every step), so for odd p
# the reduction mod p is well defined, degrees are kept, and Res_p = (Res over Q) mod p. gcd mod p of degree 0
# => Res mod p != 0 => Res over Q != 0 => coprime over Q. If every prime gives degree >= 1 the pair is NOT certified
# by code B (UNDECIDED_B); code A (PARI, gcd over Q) then decides.
# Also prints a fingerprint FP n = S_n(r) mod P0 (r = 123456789) to compare with code A.
import sys, time
PRIMES = [2305843009213693951, 1000000007, 998244353]   # 2^61-1, 1e9+7, 998244353 (all prime, odd)
P0 = 2305843009213693951; R0 = 123456789
def trim(a):
    while len(a) > 1 and a[-1] == 0: a.pop()
    return a
def mulp(a, b, p):
    # Kronecker substitution: exact integer product, then reduce
    if not a or not b: return [0]
    w = (2 * p.bit_length() + max(len(a), len(b)).bit_length() + 2)
    A = 0
    for c in reversed(a): A = (A << w) | c
    B = 0
    for c in reversed(b): B = (B << w) | c
    C = A * B; m = (1 << w) - 1; out = []
    for _ in range(len(a) + len(b) - 1):
        out.append((C & m) % p); C >>= w
    return trim(out)
def addp(a, b, p):
    n = max(len(a), len(b))
    return trim([((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % p for i in range(n)])
def scp(a, s, p): return trim([(x * s) % p for x in a])
def derp(a, p): return trim([(i * a[i]) % p for i in range(1, len(a))] or [0])
def divexact(a, b, p):
    a = a[:]; db = len(b) - 1; assert b[-1] == 1
    q = [0] * (len(a) - db)
    for k in range(len(q) - 1, -1, -1):
        c = a[k + db] % p; q[k] = c
        if c:
            for i in range(db + 1): a[k + i] = (a[k + i] - c * b[i]) % p
    assert all(x % p == 0 for x in a[:db]), 'inexact division mod p'
    return trim(q)
MU = (1, 2)   # mu = MU[0]/MU[1]; default 1/2; optional 3rd argument "a/b" (tests only)
if len(sys.argv) > 3: MU = tuple(int(x) for x in sys.argv[3].split('/'))
def umemura_mod(N, p):
    mu = (MU[0] * pow(MU[1], p - 2, p)) % p
    z = [0, 1]; S = [[1], [1]]   # S[k] = S_{k-1}
    for n in range(N):
        Sn = S[-1]; d1 = derp(Sn, p); d2 = derp(d1, p)
        t = scp(mulp(z, addp(mulp(Sn, d2, p), scp(mulp(d1, d1, p), p - 1, p), p), p), p - 1, p)
        t = addp(t, scp(mulp(Sn, d1, p), p - 1, p), p)
        t = addp(t, mulp([mu, 1], mulp(Sn, Sn, p), p), p)
        q = divexact(t, S[-2], p)
        assert q[-1] == 1 and len(q) - 1 == (n + 1) * (n + 2) // 2, 'not monic / wrong degree'
        S.append(q)
    return S[1:]   # index n -> S_n, n = 0..N
def gcddeg(a, b, p):
    a = a[:]; b = b[:]
    while not (len(b) == 1 and b[0] == 0):
        inv = pow(b[-1], p - 2, p); db = len(b) - 1
        while len(a) - 1 >= db and not (len(a) == 1 and a[0] == 0):
            c = (a[-1] * inv) % p; k = len(a) - 1 - db
            if c:
                for i in range(db): a[k + i] = (a[k + i] - c * b[i]) % p
            a.pop()
            if not a: a = [0]
            trim(a)
        a, b = b, a
    return len(a) - 1
N0, N1 = int(sys.argv[1]), int(sys.argv[2])
t0 = time.time()
SS = {p: umemura_mod(N1, p) for p in [PRIMES[0]]}
fp = SS[P0]
for n in range(N0, N1 + 1):
    v = 0
    for c in reversed(fp[n]): v = (v * R0 + c) % P0
    print('FP %d = %d' % (n, v))
cert = 0; uncert = 0; tot = 0
for n in range(N0, N1 + 1):
    for j in range(1, n):
        tot += 1; how = None
        for p in PRIMES:
            if p not in SS: SS[p] = umemura_mod(N1, p)
            d = gcddeg(SS[p][n], SS[p][j], p)
            if d == 0: how = p; break
        if how is None:
            uncert += 1; print('PAIR %d %d B_NOT_CERTIFIED' % (j, n))
        else:
            cert += 1; print('PAIR %d %d B_COPRIME p=%d' % (j, n, how))
    sys.stdout.flush()
print('PRED B_rows_%d_%d = certified %d not_certified %d of %d' % (N0, N1, cert, uncert, tot))
print('UNDECIDED B_rows_%d_%d = %d' % (N0, N1, uncert))
print('BEND t=%.1fs' % (time.time() - t0))
