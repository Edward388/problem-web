# Opposing pass C (r16): odd-order exclusion by the models E/Q(E[l]).
import sys, numpy as np
def oddpart(n):
    while n % 2 == 0: n //= 2
    return n
def mul(a, b, l):
    return ((a[0]*b[0]+a[1]*b[2]) % l, (a[0]*b[1]+a[1]*b[3]) % l, (a[2]*b[0]+a[3]*b[2]) % l, (a[2]*b[1]+a[3]*b[3]) % l)
def mpow(a, e, l):
    r = (1, 0, 0, 1)
    while e:
        if e & 1: r = mul(r, a, l)
        a = mul(a, a, l); e >>= 1
    return r
def q_a(l):
    order = (l*l-1)*(l*l-l); m = oddpart(order); ev = 0; tot = 0
    for a in range(l):
        for b in range(l):
            for c in range(l):
                for d in range(l):
                    if (a*d-b*c) % l == 0: continue
                    tot += 1
                    if mpow((a, b, c, d), m, l) != (1, 0, 0, 1): ev += 1
    return ev, tot
# implementation (b): parity from eigenvalues of x^2 - t x + n over F_l / F_{l^2}
def nonres(l):
    for z in range(2, l):
        if pow(z, (l-1)//2, l) == l-1: return z
def f2mul(x, y, l, z):  # elements u + v w, w^2 = z
    return ((x[0]*y[0] + z*x[1]*y[1]) % l, (x[0]*y[1] + x[1]*y[0]) % l)
def f2pow(x, e, l, z):
    r = (1, 0)
    while e:
        if e & 1: r = f2mul(r, x, l, z)
        x = f2mul(x, x, l, z); e >>= 1
    return r
def even_from_charpoly(t, n, l, z):
    # roots of x^2 - t x + n; even order iff some root has even multiplicative order
    inv2 = pow(2, l-2, l); disc = (t*t - 4*n) % l
    m2 = oddpart(l*l-1)
    if disc == 0:
        roots = [((t*inv2) % l, 0)]
    elif pow(disc, (l-1)//2, l) == 1:
        s = next(s for s in range(l) if s*s % l == disc)
        roots = [(((t+s)*inv2) % l, 0), (((t-s)*inv2) % l, 0)]
    else:  # sqrt(disc) = c w with c^2 z = disc
        c = next(c for c in range(1, l) if c*c*z % l == disc)
        roots = [((t*inv2) % l, (c*inv2) % l)]  # conjugate has the same order
    return any(f2pow(r, m2, l, z) != (1, 0) for r in roots)
def q_b(l):
    z = nonres(l); ev = 0; tot = 0
    for a in range(l):
        for b in range(l):
            for c in range(l):
                for d in range(l):
                    n = (a*d-b*c) % l
                    if n == 0: continue
                    tot += 1
                    if even_from_charpoly((a+d) % l, n, l, z): ev += 1
    return ev, tot
LS = [3, 5, 7, 11, 13]
qs = {}
for l in LS:
    ea, ta = q_a(l); eb, tb = q_b(l)
    qs[l] = ea/ta
    print("PO-1 l=%d q_a=%d/%d=%.4f q_b=%d/%d=%.4f agree=%s 1-q=%.4f" % (l, ea, ta, ea/ta, eb, tb, eb/tb, ea == eb, 1-ea/ta))
# PO-2: E: y^2 = x^3 + x + 1
def primes(n):
    s = np.ones(n+1, bool); s[:2] = False
    for i in range(2, int(n**0.5)+1):
        if s[i]: s[i*i::i] = False
    return np.nonzero(s)[0]
X = 20000; tot = 0; passall = 0; ss = 0; sspass = 0
zs = {l: nonres(l) for l in LS}
for p in primes(X):
    p = int(p)
    if p <= 50 or p == 31: continue
    x = np.arange(p, dtype=np.int64)
    f = (x*x % p * x + x + 1) % p
    sq = np.zeros(p, np.int64); sq[(x*x) % p] = 1
    leg = np.where(f == 0, 0, np.where(sq[f] == 1, 1, -1))
    ap = -int(leg.sum())
    tot += 1
    ok = all(even_from_charpoly(ap % l, p % l, l, zs[l]) for l in LS if p != l)
    passall += ok
    if ap == 0:
        ss += 1; sspass += ok
pred = 1.0
for l in LS: pred *= qs[l]
print("PO-2 good primes %d, share even mod all l in %s = %.4f, prod q_l = %.4f; supersingular %d, of which pass %d" % (tot, LS, passall/tot, pred, ss, sspass))
