"""Second check of Rawat-Heeger-Martiniani (NeurIPS 2024, arXiv 2409.18946v3) Conjecture 5.3 at n = 1, wr = -1.
Model (paper Eq. 16):  tau_y y' = -y + b z + (1 - sqrt(max(a,0))) wr y
                       tau_a a' = -a + b0^2 sigma^2 + w y^2 max(a,0)
Part A (exact): Fraction arithmetic only. Fixed points with a > 0 (a <= 0 is impossible: it forces a = c > 0)
  are parametrised by s = sqrt(a) > 0, y = b z / (1 - wr + wr s); the a-equation becomes a polynomial in s.
  Real roots isolated with a Sturm sequence over Q; each root bracketed to width < 2^-80;
  the Jacobian (a rational function of s) is evaluated with Fractions at both bracket ends.
Part B (independent numeric): Newton from a grid on the raw vector field (no reduction), eigenvalues for many taus.
No third-party packages beyond numpy.
"""
from fractions import Fraction as Fr
import math

# ---------- polynomials over Q (lists of Fractions, lowest degree first) ----------
def trim(p):
    while len(p) > 1 and p[-1] == 0: p = p[:-1]
    return p
def add(p, q):
    n = max(len(p), len(q)); return trim([(p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0) for i in range(n)])
def mul(p, q):
    r = [Fr(0)]*(len(p)+len(q)-1)
    for i, x in enumerate(p):
        for j, y in enumerate(q): r[i+j] += x*y
    return trim(r)
def scal(c, p): return trim([c*x for x in p])
def deriv(p): return trim([i*p[i] for i in range(1, len(p))] or [Fr(0)])
def ev(p, x):
    r = Fr(0)
    for cf in reversed(p): r = r*x + cf
    return r
def prem(p, q):
    p = p[:]
    while len(p) >= len(q) and any(p):
        f = p[-1]/q[-1]; sh = len(p)-len(q)
        for i in range(len(q)): p[i+sh] -= f*q[i]
        p = trim(p)
        if len(p) < len(q) or (len(p) == 1 and p[0] == 0): break
    return trim(p)
def sturm(p):
    seq = [p, deriv(p)]
    while len(seq[-1]) > 1 or seq[-1][0] != 0:
        r = prem(seq[-2], seq[-1])
        if len(r) == 1 and r[0] == 0: break
        seq.append(scal(Fr(-1), r))
    return seq
def var(seq, x):
    v = [ev(q, x) for q in seq]; v = [t for t in v if t != 0]
    return sum(1 for i in range(len(v)-1) if (v[i] > 0) != (v[i+1] > 0))
def isolate(p, lo, hi, width=Fr(1, 2**80)):
    seq = sturm(p); out = []
    stack = [(lo, hi)]
    while stack:
        l, h = stack.pop(); n = var(seq, l) - var(seq, h)
        if n == 0: continue
        if n == 1 and h - l < width: out.append((l, h)); continue
        m = (l+h)/2
        if ev(p, m) == 0: out.append((m, m)); stack += [(l, m - width/4), (m + width/4, h)]; continue
        stack += [(l, m), (m, h)]
    return sorted(out)

def exact_case(b, z, b0, sig, w, wr=Fr(-1)):
    b, z, b0, sig, w, wr = map(Fr, (b, z, b0, sig, w, wr))
    c = b0*b0*sig*sig
    # q(s) = 1 - wr + wr s ; y = b z / q(s)
    q = [1 - wr, wr]
    # a-equation with a = s^2:  s^2 (1 - w y^2) = c   <=>  s^2 (q^2 - w b^2 z^2) - c q^2 = 0
    q2 = mul(q, q)
    P = add(mul([Fr(0), Fr(0), Fr(1)], add(q2, [-w*b*b*z*z])), scal(-c, q2))
    rows = []
    if z == 0:
        # y q(s) = 0: y = 0 (then s^2 = c) or q(s) = 0 (s = 2 for wr = -1; then 4 (1 - w y^2) = c)
        cand = [(Fr(0), 'sqrt(c)', c)]
        if c < 4 and w > 0: cand.append(('+-sqrt((1-c/4)/w)', 2, None))
        # only the y = 0 branch exists when c >= 4; it has s = sqrt(c) exactly
        s2 = c
        s_lo = Fr(math.isqrt(int(c*10**40)), 10**20); s_hi = s_lo + Fr(1, 10**20)
        brackets = [(s_lo, s_hi)] if c >= 4 else []
        yfun = lambda s: Fr(0)
        note = 'z = 0; s = 2 branch exists iff c < 4' 
    else:
        bound = 2 + sum(abs(x) for x in P)/abs(P[-1])   # Cauchy bound
        brackets = isolate(P, Fr(0), bound)
        yfun = lambda s: b*z/ev(q, s)
        note = 'degree %d polynomial, %d positive roots' % (len(P)-1, len(brackets))
    for (l, h) in brackets:
        vals = []
        for s in (l, h):
            y = yfun(s); a = s*s
            j11 = -1 + (1 - s)*wr            # times tau_y
            j12 = -wr*y/(2*s)                # times tau_y
            j21 = 2*w*y*a                    # times tau_a
            j22 = -1 + w*y*y                 # times tau_a
            vals.append((j11*j22 - j12*j21, j11, j22, y, a))
        same = all((vals[0][i] > 0) == (vals[1][i] > 0) for i in range(3))
        rows.append(dict(s=float(l), y=float(vals[0][3]), a=float(vals[0][4]),
                         det_tt=float(vals[0][0]), J11_ty=float(vals[0][1]), J22_ta=float(vals[0][2]),
                         signs_certified=same,
                         verdict=('SADDLE (det<0): unstable for every tau_y, tau_a > 0' if vals[0][0] < 0 and vals[1][0] < 0 and same else
                                  'det>0, J11<0, J22<0: stable for every tau' if vals[0][0] > 0 and vals[0][1] < 0 and vals[0][2] < 0 and same else
                                  'depends on taus / not certified')))
    return note, rows

def numeric_scan(b, z, b0, sig, w, wr=-1.0):
    import numpy as np
    c = b0*b0*sig*sig
    def F(y, a):
        ap = max(a, 0.0); return np.array([-y + b*z + (1 - math.sqrt(ap))*wr*y, -a + c + w*y*y*ap])
    roots = []
    for y0 in np.linspace(-20, 20, 41):
        for a0 in np.linspace(0.01, 200, 41):
            x = np.array([y0, a0])
            for _ in range(80):
                y, a = x
                if a <= 1e-12: break
                Jm = np.array([[-1 + (1 - math.sqrt(a))*wr, -wr*y/(2*math.sqrt(a))], [2*w*y*a, -1 + w*y*y]])
                try: dx = np.linalg.solve(Jm, -F(y, a))
                except np.linalg.LinAlgError: break
                x = x + dx
                if np.linalg.norm(dx) < 1e-13: break
            if x[1] > 0 and np.linalg.norm(F(*x)) < 1e-10 and not any(np.linalg.norm(x - r) < 1e-7 for r in roots):
                roots.append(x)
    rows = []
    for (y, a) in roots:
        worst = -1e9
        for ty in [1e-3, 1e-1, 1, 10, 1e3]:
            for ta in [1e-3, 1e-1, 1, 10, 1e3]:
                Jm = np.array([[(-1 + (1 - math.sqrt(a))*wr)/ty, -wr*y/(2*math.sqrt(a)*ty)], [2*w*y*a/ta, (-1 + w*y*y)/ta]])
                mr = max(np.linalg.eigvals(Jm).real)
                worst = mr if worst == -1e9 else min(worst, mr)
        rows.append((float(y), float(a), worst))
    return rows

cases = [  # (b, z, b0, sigma, w): all > 0 except z; |z| <= 1; wr = -1 has max singular value 1
    (1, 1, 1, 3, 1),
    (1, Fr(1, 2), 1, 3, 1),
    (2, -1, 3, 1, 5),
    (1, 0, 1, 3, 1),
    (Fr(1, 2), 1, 1, Fr(21, 10), Fr(1, 10)),
    (1, 1, 1, Fr(201, 100), 100),
]
for cs in cases:
    print('CASE (b, z, b0, sigma, w) =', tuple(str(x) for x in cs), ' b0*sigma =', float(Fr(cs[2])*Fr(cs[3])))
    note, rows = exact_case(*cs)
    print('  exact:', note)
    for r in rows: print('   ', r)
    print('  numeric (min over 25 tau pairs of max Re lambda; >0 means unstable for all tested taus):')
    for r in numeric_scan(*[float(x) for x in cs]): print('    y=%.9g a=%.9g  min_tau maxRe=%.4g' % r)
print('NOTE b0*sigma = 1 < 2, z = 1, w = 1 (also no stable FP, see SECOND_ORGANICS.md):')
note, rows = exact_case(1, 1, 1, 1, 1)
print('  exact:', note)
for r in rows: print('   ', r)
print('CONTROL b0*sigma = 1, z = 1/10 (code must find a stable FP):')
note, rows = exact_case(1, Fr(1, 10), 1, 1, 1)
print('  exact:', note)
for r in rows: print('   ', r)
print('ALL DONE')
