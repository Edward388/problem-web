#!/usr/bin/env python3
"""U3d (r70 H-ROBUST-AMP): D(lambda) = rho_G - rho_KN on lambda in [0,1] at fixed rational r, G = K_{a,b}, as an exact
rational function of lambda (exact interpolation from exact values, checked at extra points), sign structure certified by
Sturm sequences (integer polynomials, primitive pseudo-remainders). Uses Code A for point values."""
import sys, os, time, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from lumped_kab import rho_kab, rho_kn, kn_rates

def interp(xs, ys):
    """Newton interpolation -> coefficient list (low to high), exact."""
    n = len(xs); c = list(ys)
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1):
            c[i] = (c[i] - c[i - 1]) / (xs[i] - xs[i - j])
    poly = [Fr(0)]
    for k in range(n - 1, -1, -1):
        # poly = poly * (x - xs[k]) + c[k]
        new = [Fr(0)] * (len(poly) + 1)
        for i, a in enumerate(poly):
            new[i + 1] += a; new[i] -= a * xs[k]
        new[0] += c[k]; poly = new
    while len(poly) > 1 and poly[-1] == 0: poly.pop()
    return poly

def ev(p, x):
    s = Fr(0)
    for a in reversed(p): s = s * x + a
    return s

def pmul(p, q):
    out = [Fr(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a == 0: continue
        for j, b in enumerate(q): out[i + j] += a * b
    return out

def psub(p, q):
    n = max(len(p), len(q)); out = [(p[i] if i < len(p) else 0) - (q[i] if i < len(q) else 0) for i in range(n)]
    while len(out) > 1 and out[-1] == 0: out.pop()
    return out

def to_int(p):
    L = 1
    for a in p: L = L * a.denominator // math.gcd(L, a.denominator)
    q = [int(a * L) for a in p]
    g = 0
    for a in q: g = math.gcd(g, a)
    return [a // g for a in q] if g else q

def ideriv(p): return [i * p[i] for i in range(1, len(p))] or [0]

def iprem(f, g):
    """pseudo-remainder of integer polys: lc(g)^(df-dg+1) f = Q g + R."""
    f = list(f); dg = len(g) - 1; lc = g[-1]
    k = len(f) - 1 - dg + 1
    while len(f) - 1 >= dg and any(f):
        if f[-1] == 0: f.pop(); continue
        lf = f[-1]; sh = len(f) - 1 - dg
        f = [a * lc for a in f]
        for i, b in enumerate(g): f[i + sh] -= lf * b
        f.pop(); k -= 1
        while len(f) > 1 and f[-1] == 0: f.pop()
    # remaining multiplications by lc to reach exponent df-dg+1
    for _ in range(max(k, 0)): f = [a * lc for a in f]
    while len(f) > 1 and f[-1] == 0: f.pop()
    return f, (len(f), )

def sturm_seq(p):
    seq = [p, ideriv(p)]
    while True:
        f, g = seq[-2], seq[-1]
        if len(g) == 1: break
        k = len(f) - len(g) + 1
        R, _ = iprem(f, g)
        if not any(R): break
        s = 1 if (g[-1] > 0 or k % 2 == 0) else -1   # sign of lc(g)^k
        R = [-s * a for a in R]
        c = 0
        for a in R: c = math.gcd(c, a)
        R = [a // c for a in R]
        seq.append(R)
    return seq

def iev(p, x):
    s = Fr(0)
    for a in reversed(p): s = s * x + a
    return s

def var(seq, x):
    sg = [v for v in ((iev(p, x) > 0) - (iev(p, x) < 0) for p in seq) if v != 0]
    return sum(1 for i in range(1, len(sg)) if sg[i] != sg[i - 1])

def nroots(seq, lo, hi):
    """distinct real roots in (lo, hi], valid when p(lo) != 0, p(hi) != 0 (or at hi counted)."""
    return var(seq, lo) - var(seq, hi)

def rational_D(a, b, r, check=3):
    N = a + b; n = (a + 1) * (b + 1) - 2
    xs = [Fr(t, n) for t in range(n + 1)]
    PG, QG = [], []
    for x in xs:
        rho, det = rho_kab(a, b, r, x, want_det=True)
        QG.append(det); PG.append(rho * det)
    PGp, QGp = interp(xs, PG), interp(xs, QG)
    m = N - 1
    xk = [Fr(t, m) for t in range(m + 1)]
    PK, QK = [], []
    for x in xk:
        ups, _ = kn_rates(N, r, x); U = Fr(1)
        for u in ups: U *= u
        rk = rho_kn(N, r, x); PK.append(U); QK.append(U / rk)
    PKp, QKp = interp(xk, PK), interp(xk, QK)
    for t in range(check):
        x = Fr(2 * t + 1, 2 * n + 7)
        g = rho_kab(a, b, r, x); k = rho_kn(N, r, x)
        assert ev(PGp, x) / ev(QGp, x) == g, "interp check G"
        assert ev(PKp, x) / ev(QKp, x) == k, "interp check K"
    H = psub(pmul(PGp, QKp), pmul(PKp, QGp))
    return H, QGp, QKp

def analyse(a, b, r, width=Fr(1, 1024)):
    H, QG, QK = rational_D(a, b, r)
    out = {"a": a, "b": b, "r": r, "degH": len(H) - 1}
    for nm, q in (("QG", QG), ("QK", QK)):
        qi = to_int(q); sq = sturm_seq(qi)
        z = nroots(sq, Fr(0), Fr(1)) + (1 if iev(qi, Fr(0)) == 0 else 0)
        sgn0 = (iev(qi, Fr(1, 2)) > 0) - (iev(qi, Fr(1, 2)) < 0)
        assert z == 0, nm + " has a root in [0,1]"
        out["sign_" + nm] = sgn0
    s = out["sign_QG"] * out["sign_QK"]   # D = H / (QG QK)
    if not any(H):
        out["identically_zero"] = True; return out
    Hi = to_int(H)
    # factor out roots at 0 and 1 exactly
    m1 = 0
    while iev(Hi, Fr(1)) == 0:
        # divide by (x - 1): synthetic division (integer coefficients stay integer)
        q = [0] * (len(Hi) - 1); acc = 0
        for i in range(len(Hi) - 1, 0, -1):
            acc = acc + Hi[i]; q[i - 1] = acc
        Hi = q; m1 += 1
    m0 = 0
    while Hi[0] == 0: Hi = Hi[1:]; m0 += 1
    out["zero_at_1_mult"] = m1; out["zero_at_0_mult"] = m0
    sq = sturm_seq(Hi)
    k = nroots(sq, Fr(0), Fr(1))
    out["interior_roots"] = k
    # isolate roots to the requested width
    brackets = []; stack = [(Fr(0), Fr(1))]
    while stack:
        lo, hi = stack.pop()
        c = nroots(sq, lo, hi)
        if c == 0: continue
        if c == 1 and hi - lo <= width:
            brackets.append((lo, hi)); continue
        mid = (lo + hi) / 2
        if iev(Hi, mid) == 0: brackets.append((mid, mid)); stack += [(lo, mid - width / 4), (mid, hi)]; continue
        stack += [(lo, mid), (mid, hi)]
    brackets.sort()
    out["root_brackets"] = [(str(l), str(h), float(l), float(h)) for l, h in brackets]
    # sign of D on each piece (evaluate the full H at a rational inside each piece)
    pts = [Fr(0)] + [x for br in brackets for x in br] + [Fr(1)]
    signs = []
    cuts = [Fr(0)] + [ (l + h) / 2 for l, h in brackets] + [Fr(1)]
    for i in range(len(cuts) - 1):
        lo = brackets[i - 1][1] if i > 0 else Fr(0)
        hi = brackets[i][0] if i < len(brackets) else Fr(1)
        x = (lo + hi) / 2
        v = ev(H, x) * s
        signs.append(((v > 0) - (v < 0), float(x)))
    out["piece_signs"] = signs
    v0 = ev(H, Fr(0)) * s; v1 = ev(H, Fr(1)) * s
    out["sign_at_0"] = (v0 > 0) - (v0 < 0); out["sign_at_1"] = (v1 > 0) - (v1 < 0)
    return out

if __name__ == "__main__":
    import json
    smax = int(sys.argv[1]); rs = [Fr(x) for x in sys.argv[2].split(",")]
    smin = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out"); os.makedirs(OUT, exist_ok=True)
    path = os.path.join(OUT, "U3d.jsonl")
    done = set()
    if os.path.exists(path):
        for l in open(path): o = json.loads(l); done.add((o["a"], o["b"], o["r"]))
    T0 = time.time()
    with open(path, "a") as f:
        for s in range(smin, smax + 1):
            for a in range(1, s // 2 + 1):
                for r in rs:
                    if (a, s - a, str(r)) in done: continue
                    if time.time() - T0 > float(os.environ.get("BUDGET", "25")): print("BUDGET STOP", a, s - a, r); sys.exit(0)
                    t = time.time(); o = analyse(a, s - a, r); o["r"] = str(r); o["sec"] = round(time.time() - t, 2)
                    f.write(json.dumps(o) + "\n"); f.flush()
    print("UNIT COMPLETE U3d", smax)
