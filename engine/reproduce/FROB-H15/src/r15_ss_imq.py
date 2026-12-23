#!/usr/bin/env python3
"""Well FROB round 15: supersingular primes of elliptic curves over imaginary quadratic fields K = Q(sqrt d),
split vs inert, by structure class (BC base change, QT Q-curve twist, GN generic no 2-torsion, GT generic full 2-torsion, CM controls).
Predictions P15-1..P15-6 in the engine's notes, sec. 14.0 (committed before this code ran).
Usage:
  r15_ss_imq.py gen OUT.json                      # build the curve list (seed 15)
  r15_ss_imq.py validate CURVES.json PMAX          # method 1 / method 2 / naive point counts for small p
  r15_ss_imq.py run CURVES.json I0 I1 X CKPT       # curves I0..I1-1, primes 50 < p <= X; one JSON line per finished curve; resumes from CKPT
Method 1: x-only ladder order test (negatives certain). Method 2: Hasse invariant (coefficient of x^(p-1) in f^((p-1)/2)). Every positive of method 1 is
checked by method 2; a disagreement is reported as MISMATCH (a bug).
"""
import sys, json, random, time, os
from fractions import Fraction as Fr

CMJ = {0, 1728, -3375, 8000, -32768, 54000, 287496, -884736, -12288000, 16581375, -884736000, -147197952000, -262537412640768000}

def primes_upto(n):
    s = bytearray([1]) * (n + 1); s[0:2] = b'\x00\x00'
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i*i::i] = bytearray(len(s[i*i::i]))
    return [i for i in range(n + 1) if s[i]]

def sqrt_mod(a, p):
    a %= p
    if a == 0: return 0
    if pow(a, (p - 1) // 2, p) != 1: return None
    if p % 4 == 3: return pow(a, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1: z += 1
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1: t2 = t2 * t2 % p; i += 1
        b = pow(c, 1 << (m - i - 1), p); m, c, t, r = i, b * b % p, t * b * b % p, r * b % p
    return r

# ---------- F_p and F_{p^2} = F_p[s]/(s^2 - d) as small classes of functions ----------
class Fp:
    def __init__(s, p): s.p = p
    def add(s, x, y): return (x + y) % s.p
    def sub(s, x, y): return (x - y) % s.p
    def mul(s, x, y): return x * y % s.p
    def sm(s, k, x): return k * x % s.p
    def zero(s): return 0
    def one(s): return 1
    def iszero(s, x): return x % s.p == 0
    def rand(s, R): return R.randrange(1, s.p)
class Fp2:
    def __init__(s, p, d): s.p = p; s.d = d % p
    def add(s, x, y): return ((x[0] + y[0]) % s.p, (x[1] + y[1]) % s.p)
    def sub(s, x, y): return ((x[0] - y[0]) % s.p, (x[1] - y[1]) % s.p)
    def mul(s, x, y):
        p = s.p; return ((x[0] * y[0] + s.d * x[1] * y[1]) % p, (x[0] * y[1] + x[1] * y[0]) % p)
    def sm(s, k, x): return (k * x[0] % s.p, k * x[1] % s.p)
    def zero(s): return (0, 0)
    def one(s): return (1, 0)
    def iszero(s, x): return x[0] % s.p == 0 and x[1] % s.p == 0
    def rand(s, R): return (R.randrange(s.p), R.randrange(1, s.p))

def ladder(F, a, b, x0, n):
    """x-only Montgomery ladder on y^2 = x^3 + a x + b (Brier-Joye); returns (X:Z) of [n](x0). (0:0) propagates (counted as 'killed')."""
    mul, add, sub, sm = F.mul, F.add, F.sub, F.sm
    def dbl(X, Z):
        XX = mul(X, X); ZZ = mul(Z, Z)
        t = sub(XX, mul(a, ZZ)); X2 = sub(mul(t, t), sm(8, mul(b, mul(X, mul(Z, ZZ)))))
        Z2 = sm(4, mul(Z, add(mul(X, XX), add(mul(a, mul(X, ZZ)), mul(b, mul(Z, ZZ))))))
        return X2, Z2
    def dadd(X1, Z1, X2, Z2):
        Z1Z2 = mul(Z1, Z2); t = sub(mul(X1, X2), mul(a, Z1Z2))
        Xp = sub(mul(t, t), sm(4, mul(b, mul(Z1Z2, add(mul(X1, Z2), mul(X2, Z1))))))
        u = sub(mul(X1, Z2), mul(X2, Z1)); Zp = mul(x0, mul(u, u))
        return Xp, Zp
    R0 = (x0, F.one()); R1 = dbl(*R0)
    for bit in bin(n)[3:]:
        if bit == '1': R0 = dadd(*R0, *R1); R1 = dbl(*R1)
        else: R1 = dadd(*R0, *R1); R0 = dbl(*R0)
    return R0

def m1_split(p, a, b, R):
    F = Fp(p)
    for _ in range(3):
        x0 = F.rand(R)
        if not F.iszero(F.add(F.mul(x0, F.mul(x0, x0)), F.add(F.mul(a, x0), b))): break
    X, Z = ladder(F, a, b, x0, p + 1)
    return F.iszero(Z)

def m1_inert(p, d, a, b, R):
    """returns set of t-classes {0, 1, 2} (t = 0, +-p, +-2p) consistent with the point; empty set = not supersingular."""
    F = Fp2(p, d)
    for _ in range(3):
        x0 = F.rand(R)
        if not F.iszero(F.add(F.mul(x0, F.mul(x0, x0)), F.add(F.mul(a, x0), b))): break
    XQ, ZQ = ladder(F, a, b, x0, p * p + 1)
    if F.iszero(ZQ): return {0}
    X1, Z1 = ladder(F, a, b, x0, p)
    X2, Z2 = ladder(F, a, b, x0, 2 * p)
    out = set()
    if not F.iszero(Z1) and F.iszero(F.sub(F.mul(XQ, Z1), F.mul(X1, ZQ))): out.add(1)
    if not F.iszero(Z2) and F.iszero(F.sub(F.mul(XQ, Z2), F.mul(X2, ZQ))): out.add(2)
    return out

def hasse(F, p, a, b):
    """coefficient of x^(p-1) in (x^3 + a x + b)^((p-1)/2); zero iff supersingular."""
    m = (p - 1) // 2
    fact = [1] * (m + 1)
    for i in range(1, m + 1): fact[i] = fact[i - 1] * i % p
    inv = [1] * (m + 1); inv[m] = pow(fact[m], p - 2, p)
    for i in range(m, 0, -1): inv[i - 1] = inv[i] * i % p
    lo, hi = (m + 1) // 2, (p - 1) // 3
    if lo > hi: return F.zero()
    jmax = p - 1 - 3 * lo; kmax = 2 * hi - m
    pa = [F.one()]
    for _ in range(jmax): pa.append(F.mul(pa[-1], a))
    pb = [F.one()]
    for _ in range(max(kmax, 0)): pb.append(F.mul(pb[-1], b))
    s = F.zero()
    for i in range(lo, hi + 1):
        j = p - 1 - 3 * i; k = 2 * i - m
        c = fact[m] * inv[i] % p * inv[j] % p * inv[k] % p
        s = F.add(s, F.sm(c, F.mul(pa[j], pb[k])))
    return s

# ---------- Q(sqrt d) helpers for generation ----------
def qmul(x, y, d): return (x[0] * y[0] + d * x[1] * y[1], x[0] * y[1] + x[1] * y[0])
def qinv(x, d):
    n = x[0] * x[0] - d * x[1] * x[1]; return (Fr(x[0]) / n, Fr(-x[1]) / n)
def jinv(a, b, d):
    a3 = qmul(a, qmul(a, a, d), d); b2 = qmul(b, b, d)
    den = (4 * a3[0] + 27 * b2[0], 4 * a3[1] + 27 * b2[1])
    if den == (0, 0): return None
    num = (6912 * a3[0], 6912 * a3[1]); return qmul(num, qinv(den, d), d)

def red(x, r, p): return (x[0] + x[1] * r) % p
def naive_ap(p, a, b):
    s = 0
    for x in range(p):
        v = (x * x * x + a * x + b) % p
        if v: s += 1 if pow(v, (p - 1) // 2, p) == 1 else -1
    return -s

def has_root_in_K(a, b, d):
    """certificate of NO root in K: a split prime p with x^3 + a x + b rootless mod P (a root in O_K would reduce to a root mod every P)."""
    for p in primes_upto(400):
        if p < 5 or d % p == 0: continue
        r = sqrt_mod(d, p)
        if r is None: continue
        A, B = red(a, r, p), red(b, r, p)
        if (4 * A ** 3 + 27 * B ** 2) % p == 0: continue
        if all((x * x * x + A * x + B) % p for x in range(p)): return False
    return True

def split_cert(a, b, d, kind):
    """kind 'nonQ': some split p < 400 with |a_P| != |a_Pbar|; kind 'notBC': some split p with a_P = -a_Pbar != 0."""
    for p in primes_upto(400):
        if p < 5 or d % p == 0: continue
        r = sqrt_mod(d, p)
        if r is None: continue
        A1, B1, A2, B2 = red(a, r, p), red(b, r, p), red(a, -r, p), red(b, -r, p)
        if (4 * A1 ** 3 + 27 * B1 ** 2) % p == 0 or (4 * A2 ** 3 + 27 * B2 ** 2) % p == 0: continue
        t1, t2 = naive_ap(p, A1, B1), naive_ap(p, A2, B2)
        if kind == 'nonQ' and abs(t1) != abs(t2): return p
        if kind == 'notBC' and t1 == -t2 and t1 != 0: return p
    return None

def gen(path):
    R = random.Random(15); curves = []
    for d in (-1, -2, -7):
        n = {'BC': 0, 'QT': 0, 'GN': 0, 'GT': 0}
        while n['BC'] < 20 or n['QT'] < 20:
            A, B = R.randint(-30, 30), R.randint(-30, 30)
            if A == 0 or B == 0 or 4 * A ** 3 + 27 * B ** 2 == 0: continue
            j = Fr(6912 * A ** 3, 4 * A ** 3 + 27 * B ** 2)
            if j.denominator == 1 and int(j) in CMJ: continue
            if n['BC'] < 20:
                curves.append({'d': d, 'cls': 'BC', 'a': [A, 0], 'b': [B, 0]}); n['BC'] += 1; continue
            u, v = R.randint(-5, 5), R.randint(1, 5)
            al = (u, v); al2 = qmul(al, al, d); al3 = qmul(al2, al, d)
            a = (A * al2[0], A * al2[1]); b = (B * al3[0], B * al3[1])
            c = split_cert(a, b, d, 'notBC')
            if c is None: continue
            curves.append({'d': d, 'cls': 'QT', 'a': list(a), 'b': list(b), 'alpha': [u, v], 'base': [A, B], 'cert_p': c}); n['QT'] += 1
        while n['GN'] < 40:
            a = (R.randint(-30, 30), R.randint(-30, 30)); b = (R.randint(-30, 30), R.randint(-30, 30))
            if a[1] == 0 and b[1] == 0: continue
            j = jinv(a, b, d)
            if j is None or j[1] == 0: continue
            if has_root_in_K(a, b, d): continue
            c = split_cert(a, b, d, 'nonQ')
            if c is None: continue
            curves.append({'d': d, 'cls': 'GN', 'a': list(a), 'b': list(b), 'cert_p': c}); n['GN'] += 1
        while n['GT'] < 40:
            e1 = (R.randint(-10, 10), R.randint(-10, 10)); e2 = (R.randint(-10, 10), R.randint(-10, 10))
            e3 = (-e1[0] - e2[0], -e1[1] - e2[1])
            if len({e1, e2, e3}) < 3: continue
            s = [qmul(e1, e2, d), qmul(e1, e3, d), qmul(e2, e3, d)]
            a = (s[0][0] + s[1][0] + s[2][0], s[0][1] + s[1][1] + s[2][1]); pr = qmul(s[0], e3, d); b = (-pr[0], -pr[1])
            j = jinv(a, b, d)
            if j is None or j[1] == 0: continue
            c = split_cert(a, b, d, 'nonQ')
            if c is None: continue
            curves.append({'d': d, 'cls': 'GT', 'a': list(a), 'b': list(b), 'e': [list(e1), list(e2), list(e3)], 'cert_p': c}); n['GT'] += 1
        curves.append({'d': d, 'cls': 'CM4', 'a': [-1, 0], 'b': [0, 0]})
        curves.append({'d': d, 'cls': 'CM3', 'a': [0, 0], 'b': [1, 0]})
    for i, c in enumerate(curves): c['id'] = i
    json.dump(curves, open(path, 'w'), indent=0)
    print('curves', len(curves))

def norm_disc_bad(c, p, r):
    a, b = c['a'], c['b']
    if r is None:  # inert: test in F_{p^2}
        F = Fp2(p, c['d']); A = (a[0] % p, a[1] % p); B = (b[0] % p, b[1] % p)
        D = F.add(F.sm(4, F.mul(A, F.mul(A, A))), F.sm(27, F.mul(B, B))); return F.iszero(D)
    for rr in (r, -r):
        A, B = red(a, rr, p), red(b, rr, p)
        if (4 * A ** 3 + 27 * B ** 2) % p == 0: return True
    return False

def run_curve(c, X, PR):
    """Method 1 filters; method 2 (Hasse invariant) decides every positive, except CM controls above p = 20000 where only every 50th
    positive is decided by method 2 (the rest counted as 'm1only'). After a method-2 'supersingular', method 1 is re-run on a fresh point:
    it must be positive again (a supersingular curve kills every point), else MISMATCH (a bug)."""
    d = c['d']; R = random.Random(1000 + c['id']); cm = c['cls'].startswith('CM')
    res = {'id': c['id'], 'd': d, 'cls': c['cls'], 'X': X, 'ss_split': [], 'ss_inert': [], 'n_split': 0, 'n_inert': 0,
           'mismatch': [], 'm1_false_pos': 0, 'm1only': 0, 'm2_checked': 0}
    npos = 0
    def decide(p):
        nonlocal npos
        npos += 1
        return (not cm) or p <= 20000 or npos % 50 == 0
    for p in PR:
        if p <= 50 or p > X or d % p == 0: continue
        r = sqrt_mod(d, p)
        if norm_disc_bad(c, p, r): continue
        a, b = c['a'], c['b']
        if r is not None:
            res['n_split'] += 1; hit = []
            for k, rr in enumerate((r, -r)):
                A, B = red(a, rr, p), red(b, rr, p)
                if m1_split(p, A, B, R):
                    if decide(p):
                        res['m2_checked'] += 1
                        if hasse(Fp(p), p, A, B) % p == 0:
                            hit.append(k)
                            if not m1_split(p, A, B, R): res['mismatch'].append(['split', p, k])
                        else: res['m1_false_pos'] += 1
                    else: hit.append(k); res['m1only'] += 1
            if hit: res['ss_split'].append([p, hit])
        else:
            res['n_inert'] += 1
            A = (a[0] % p, a[1] % p); B = (b[0] % p, b[1] % p)
            t = m1_inert(p, d, A, B, R)
            if t:
                if decide(p):
                    res['m2_checked'] += 1
                    F = Fp2(p, d)
                    if F.iszero(hasse(F, p, A, B)):
                        t2 = m1_inert(p, d, A, B, R)
                        if not t2: res['mismatch'].append(['inert', p])
                        res['ss_inert'].append([p, sorted((t & t2) or t)])
                    else: res['m1_false_pos'] += 1
                else: res['ss_inert'].append([p, sorted(t)]); res['m1only'] += 1
    return res

def validate(path, pmax):
    curves = json.load(open(path)); t0 = time.time(); bad = 0; n = 0
    pick = [c for c in curves if c['id'] % 9 == 0][:14]
    for c in pick:
        d = c['d']; R = random.Random(7)
        for p in primes_upto(pmax):
            if p < 5 or d % p == 0: continue
            r = sqrt_mod(d, p)
            if norm_disc_bad(c, p, r): continue
            a, b = c['a'], c['b']
            if r is not None:
                for rr in (r, -r):
                    A, B = red(a, rr, p), red(b, rr, p)
                    ss_naive = naive_ap(p, A, B) % p == 0
                    ss_h = hasse(Fp(p), p, A, B) % p == 0
                    ss_m1 = m1_split(p, A, B, R)
                    n += 1
                    if ss_naive != ss_h or (ss_h and not ss_m1): bad += 1; print('BAD split', c['id'], p, ss_naive, ss_h, ss_m1)
            elif p < 60:
                F = Fp2(p, d); A = (a[0] % p, a[1] % p); B = (b[0] % p, b[1] % p)
                # naive count over F_{p^2}: t = q + 1 - #E
                q = p * p; cnt = 1
                for x0 in range(p):
                    for x1 in range(p):
                        x = (x0, x1); v = F.add(F.mul(x, F.mul(x, x)), F.add(F.mul(A, x), B))
                        if F.iszero(v): cnt += 1
                        else:
                            w = (1, 0); base = v; e = (q - 1) // 2
                            while e:
                                if e & 1: w = F.mul(w, base)
                                base = F.mul(base, base); e >>= 1
                            cnt += 2 if w == (1, 0) else 0
                t = q + 1 - cnt
                ss_naive = t % p == 0
                ss_h = F.iszero(hasse(F, p, A, B))
                tm = m1_inert(p, d, A, B, R)
                n += 1
                if ss_naive != ss_h or (ss_h and not tm): bad += 1; print('BAD inert', c['id'], p, t, ss_h, tm)
                if ss_naive: print('inert ss', c['id'], c['cls'], p, 't =', t, 'm1 classes', sorted(tm))
    print('validated pairs', n, 'bad', bad, 'elapsed %.2f s' % (time.time() - t0))

def run(path, i0, i1, X, ckpt):
    curves = json.load(open(path)); PR = primes_upto(X); done = {}
    if os.path.exists(ckpt):
        for line in open(ckpt):
            if line.strip(): o = json.loads(line); done[o['id']] = line.strip()
    f = open(ckpt, 'a')
    for c in curves[i0:i1]:
        if c['id'] in done: continue
        t0 = time.time(); r = run_curve(c, X, PR); r['sec'] = round(time.time() - t0, 1)
        line = json.dumps(r); f.write(line + '\n'); f.flush(); os.fsync(f.fileno()); done[c['id']] = line
    f.close()
    for c in curves[i0:i1]: print('RES ' + done[c['id']])
    print('ALL DONE', i0, i1)

if __name__ == '__main__':
    t0 = time.time()
    if sys.argv[1] == 'gen': gen(sys.argv[2])
    elif sys.argv[1] == 'validate': validate(sys.argv[2], int(sys.argv[3]))
    elif sys.argv[1] == 'run': run(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6])
    print('elapsed %.2f s' % (time.time() - t0), file=sys.stderr)
