#!/usr/bin/env python3
"""Reproduce the certified first case of H-SHE-STEPS (equal-step selective harmonic elimination).

Standard library only. Exact integer / Fraction arithmetic in every certificate; floats are used only to FIND
approximate solutions, never to decide.

Problem. N switching angles 0 < theta_1 < ... < theta_N < pi/2, x_k = cos theta_k (so 1 > x_1 > ... > x_N > 0).
Equations sum_k cos(n theta_k) = sum_k T_n(x_k) = 0 for every n in the harmonic list; modulation index
m = (1/N) sum_k x_k, free in (0, 1); s = m N.
  single-phase list H1_N = 3, 5, ..., 2N - 1
  three-phase  list H3_N = first N - 1 terms of 5, 7, 11, 13, 17, 19, ... (odd, not divisible by 3)

Checks (run all, or pass the part names: yes1 yes3 no1, optionally followed by N values):
  yes1  single-phase N = 2..9: a Krawczyk certificate (exact rationals, original cosine equations, Markov's bound
        |T_n''| <= n^2 (n^2 - 1)/3 on [-1, 1]) that a strict solution exists at the stored rational s = mN.
  yes3  three-phase N = 2..20: the same certificate at the stored rational s.
  no1   single-phase N = 10..14: every stored (a, b, v) satisfies v^T Bz(s) v <= 0 on [a, b] (exact Bernstein
        coefficients), and the intervals cover [0, N]. Bz(s) is the Bezoutian of (Fh, t Fh'), where Fh is the node
        polynomial moved from (0, 1) to (0, inf); a strict solution at s with D(s) != 0 makes Bz(s) positive definite.
        The finitely many roots of D(s) are handled by openness of the solvable s-set (see README; this step is
        a written argument, not machine-checked).
Usage: python3 -I verify_she_steps.py            (everything; under a minute)
       python3 -I verify_she_steps.py no1 14      (one part, one N)
"""
import sys, os, json, math, random
from fractions import Fraction as Fr
from math import comb, factorial, lcm, gcd

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = json.load(open(os.path.join(HERE, 'she_steps_certificates.json')))

def H1(N): return list(range(3, 2 * N, 2))
def H3(N):
    out, n = [], 5
    while len(out) < N - 1:
        if n % 3: out.append(n)
        n += 2
    return out

# ---------------- polynomials in s (lists, low degree first) ----------------
def ptrim(p):
    while len(p) > 1 and p[-1] == 0: p.pop()
    return p
def padd(p, q):
    r = [0] * max(len(p), len(q))
    for i, c in enumerate(p): r[i] += c
    for i, c in enumerate(q): r[i] += c
    return ptrim(r)
def pscale(p, c): return ptrim([c * x for x in p])
def pmul(p, q):
    r = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q): r[i + j] += a * b
    return ptrim(r)
def peval(p, x):
    r = 0
    for c in reversed(p): r = r * x + c
    return r

# ---------------- reduction (single phase): odd power sums P_(2j+1) = a_j s ----------------
def a_coeffs(N):
    cur, out = {0: Fr(1)}, []
    for n in range(1, 2 * N):
        nxt = {}
        for k, c in cur.items():
            if k == 0: nxt[1] = nxt.get(1, 0) + c
            else:
                nxt[k + 1] = nxt.get(k + 1, 0) + c / 2
                nxt[abs(k - 1)] = nxt.get(abs(k - 1), 0) + c / 2
        cur = nxt
        if n % 2 == 1: out.append(cur.get(1, Fr(0)))
    return out

def g_series(N):
    a = a_coeffs(N); K = 2 * N
    ell = [Fr(0)] * K
    for j in range(N):
        if 2 * j + 1 < K: ell[2 * j + 1] = a[j] / (2 * j + 1)
    g = [[Fr(1)]]
    for k in range(1, K):
        acc = [Fr(0)]
        for i in range(1, k + 1):
            if ell[i]: acc = padd(acc, pmul([Fr(0), 2 * i * ell[i]], g[k - i]))
        g.append(pscale(acc, Fr(1, k)))
    return g

def system_at(N, g, s0):
    gv = [peval(gk, s0) for gk in g]
    A, b = [], []
    for r in range(N):
        m = 2 * r + 1
        row = []
        for i in range(1, N + 1):
            c = 1 if i == m else 0
            if m - i >= 0: c -= (-1) ** i * gv[m - i]
            row.append(Fr(c))
        A.append(row); b.append(Fr(gv[m]))
    return A, b

def det_and_solve(A, b):
    n = len(A); M = [row[:] + [bb] for row, bb in zip(A, b)]; det = Fr(1)
    for c in range(n):
        piv = next((r for r in range(c, n) if M[r][c] != 0), None)
        if piv is None: return Fr(0), None
        if piv != c: M[c], M[piv] = M[piv], M[c]; det = -det
        det *= M[c][c]; inv = 1 / M[c][c]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c] * inv
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return det, [M[i][n] / M[i][i] for i in range(n)]

def interpolate(xs, ys):
    n = len(xs); coef = list(ys)
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1):
            coef[i] = (coef[i] - coef[i - 1]) / (xs[i] - xs[i - j])
    p = [coef[-1]]
    for i in range(n - 2, -1, -1): p = padd(pmul(p, [-xs[i], Fr(1)]), [coef[i]])
    return p

def node_poly(N):
    """Integer polys [D, n_1..n_N]; Ft(s, x) = sum_i (-1)^i n_i(s) x^(N-i). Checked by an exact polynomial identity."""
    g = g_series(N); K = N * (N + 1) // 2 + 2; xs = [Fr(x) for x in range(K + 1)]
    Dv, nv = [], [[] for _ in range(N)]
    for s0 in xs:
        A, b = system_at(N, g, s0); det, e = det_and_solve(A, b); Dv.append(det)
        for i in range(N): nv[i].append(det * e[i] if e is not None else Fr(0))
    D = interpolate(xs, Dv); ns = [interpolate(xs, nv[i]) for i in range(N)]
    for r in range(N):
        m = 2 * r + 1; lhs = [Fr(0)]
        for i in range(1, N + 1):
            c = [Fr(1 if i == m else 0)]
            if m - i >= 0: c = padd(c, pscale(g[m - i], -((-1) ** i)))
            lhs = padd(lhs, pmul(c, ns[i - 1]))
        if padd(lhs, pscale(pmul(D, g[m]), -1)) != [0]: raise RuntimeError('identity check failed')
    if D == [0]: raise RuntimeError('D identically zero')
    L = 1
    for p in [D] + ns:
        for c in p: L = lcm(L, c.denominator)
    polys = [[int(c * L) for c in p] for p in [D] + ns]
    G = 0
    for p in polys:
        for c in p: G = gcd(G, c)
    return [[c // G for c in p] for p in polys]

def bez_products(N, polys):
    c = [[0] for _ in range(N + 1)]
    for i in range(N + 1):
        for j in range(i + 1):
            c[N - i + j] = padd(c[N - i + j], pscale(polys[i], (-1) ** i * comb(i, j)))
    return {(p, q): pmul(c[p], c[q]) for p in range(N + 1) for q in range(p)}

def qv_poly(prods, v):
    q = [0]
    for (p, qq), pr in prods.items():
        S = sum(v[qq + k] * v[p - 1 - k] for k in range(p - qq))
        if S: q = padd(q, pscale(pr, (qq - p) * S))
    return q

def bernstein_nonpos(q, a, b):
    d = len(q) - 1; A = Fr(a); W = Fr(b) - Fr(a)
    den = A.denominator * W.denominator
    An = A.numerator * W.denominator; Wn = W.numerator * A.denominator
    acc = [q[d]]
    for k in range(d - 1, -1, -1):
        new = [0] * (len(acc) + 1)
        for i, c in enumerate(acc): new[i] += c * An; new[i + 1] += c * Wn
        new[0] += q[k] * den ** (d - k); acc = new
    r = acc + [0] * (d + 1 - len(acc))
    fk = [factorial(k) * factorial(d - k) for k in range(d + 1)]
    for i in range(d + 1):
        if sum(comb(i, k) * fk[k] * r[k] for k in range(i + 1) if r[k]) > 0: return False
    return True

def check_no1(N):
    cert = DATA['single_no'][str(N)]
    prods = bez_products(N, node_poly(N))
    bad = [i for i, (a, b, v) in enumerate(cert) if not bernstein_nonpos(qv_poly(prods, [int(x) for x in v]), a, b)]
    iv = sorted((Fr(a), Fr(b)) for a, b, _ in cert); cur = Fr(0); gaps = 0
    for x, y in iv:
        if x > cur: gaps += 1
        cur = max(cur, y)
    if cur < N: gaps += 1
    ok = not bad and not gaps
    print('no1 single N=%d: %d intervals, failed=%d, gaps=%d -> %s' % (N, len(cert), len(bad), gaps,
          'NO certified on s in [0, N] (no strict solution for any m in (0,1); openness step see README)' if ok else 'NOT CONFIRMED'))
    return ok

# ---------------- existence: Krawczyk on the original equations ----------------
def cheb_TU(y, nmax):
    """exact T_0..T_nmax and U_0..U_nmax at y."""
    T = [Fr(1), y]; U = [Fr(1), 2 * y]
    for k in range(1, nmax): T.append(2 * y * T[k] - T[k - 1]); U.append(2 * y * U[k] - U[k - 1])
    return T, U

def fsys_float(x, H, s):
    f = [sum(math.cos(n * math.acos(max(-1.0, min(1.0, xk)))) for xk in x) for n in H] + [sum(x) - s]
    J = []
    for n in H:
        row = []
        for xk in x:
            t = math.acos(max(-1.0, min(1.0, xk)))
            row.append(n * math.sin(n * t) / math.sin(t) if abs(math.sin(t)) > 1e-300 else n * n)
        J.append(row)
    J.append([1.0] * len(x))
    return f, J

def solve_float(A, b):
    n = len(A); M = [list(map(float, A[i])) + [float(b[i])] for i in range(n)]
    for c in range(n):
        p = max(range(c, n), key=lambda r: abs(M[r][c])); M[c], M[p] = M[p], M[c]
        if M[c][c] == 0: raise ZeroDivisionError
        for r in range(n):
            if r != c:
                f = M[r][c] / M[c][c]
                M[r] = [u - f * w for u, w in zip(M[r], M[c])]
    return [M[i][n] / M[i][i] for i in range(n)]

def inv_float(A):
    n = len(A)
    cols = [solve_float(A, [1.0 if i == j else 0.0 for i in range(n)]) for j in range(n)]
    return [[cols[j][i] for j in range(n)] for i in range(n)]

def newton_float(x, H, s, it=60):
    for _ in range(it):
        f, J = fsys_float(x, H, s)
        dx = solve_float(J, f); x = [a - b for a, b in zip(x, dx)]
        if max(abs(d) for d in dx) < 1e-15: break
    return x

def krawczyk(x0, H, s, prec=120, rexp=80):
    """Certify a zero of F(x) = (sum_k T_n(x_k), n in H; sum_k x_k - s) in y + [-r, r]^N with strict order."""
    N = len(x0); nmax = max(H) if H else 1
    def Fexact(y):
        TU = [cheb_TU(yk, nmax) for yk in y]
        f = [sum(TU[k][0][n] for k in range(N)) for n in H] + [sum(y) - s]
        J = [[n * TU[k][1][n - 1] for k in range(N)] for n in H] + [[Fr(1)] * N]
        return f, J
    f, J = fsys_float(x0, H, float(s))
    C = [[Fr(c) for c in row] for row in inv_float(J)]
    y = [Fr(v) for v in x0]
    for _ in range(3):   # quasi-Newton refinement in exact arithmetic, rounded to 2^-prec
        f, _J = Fexact(y)
        y = [Fr(round((y[i] - sum(C[i][j] * f[j] for j in range(N))) * 2 ** prec), 2 ** prec) for i in range(N)]
    f, J = Fexact(y)
    r = Fr(1, 2 ** rexp)
    Lrow = [Fr(n * n * (n * n - 1), 3) for n in H] + [Fr(0)]   # Markov: |T_n''| <= n^2 (n^2 - 1)/3 on [-1, 1]
    for i in range(N):
        cf = abs(sum(C[i][j] * f[j] for j in range(N)))
        icj = sum(abs((1 if i == k else 0) - sum(C[i][j] * J[j][k] for j in range(N))) for k in range(N))
        ext = sum(abs(C[i][j]) * N * Lrow[j] for j in range(N)) * r * r
        if not (cf + icj * r + ext < r): return False, None
    ys = sorted(y, reverse=True)
    if ys != y: return False, None
    if not (y[0] + r < 1 and y[-1] - r > 0 and all(y[k] - r > y[k + 1] + r for k in range(N - 1))): return False, None
    return True, y

def initial_single(N, s0):
    """approximate nodes from the exact node polynomial at s0 (sign changes on a dyadic grid, then exact bisection)."""
    polys = node_poly(N)
    co = [Fr(0)] * (N + 1)
    for i in range(N + 1): co[N - i] = (-1) ** i * Fr(peval(polys[i], s0))
    F = lambda x: peval(co, x)
    for grid in (2 ** 12, 2 ** 16, 2 ** 20):
        pts = [Fr(k, grid) for k in range(1, grid)]
        vals = [F(p) for p in pts]
        br = [(pts[k], pts[k + 1]) for k in range(len(pts) - 1) if vals[k] == 0 or (vals[k] > 0) != (vals[k + 1] > 0)]
        if len(br) >= N: break
    roots = []
    for a, b in br[:N]:
        fa = F(a)
        for _ in range(50):
            c = (a + b) / 2; fc = F(c)
            if fc == 0: a = b = c; break
            if (fc > 0) == (fa > 0): a, fa = c, fc
            else: b = c
        roots.append(float((a + b) / 2))
    return sorted(roots, reverse=True)

def initial_three(N):
    d = DATA['three_yes'][str(N)]
    return sorted([math.cos(math.radians(t)) for t in d['theta_deg_approx']], reverse=True), Fr(d['s'])

def check_yes(phase, N):
    if phase == 'single':
        s = Fr(DATA['single_yes_s0'][str(N)]); x0 = initial_single(N, s); H = H1(N)
    else:
        x0, s = initial_three(N); H = H3(N)
    x0 = newton_float(x0, H, float(s))
    ok, y = krawczyk(x0, H, s)
    th = ', '.join('%.4f' % math.degrees(math.acos(float(v))) for v in y) if ok else '-'
    print('yes %s N=%d at m = %s (= %.6f): %s; theta (deg) ~ %s' % (phase, N, s / N, float(s / N),
          'strict solution certified (Krawczyk, exact, box half-width 2^-80)' if ok else 'NOT CONFIRMED', th))
    return ok

def main():
    args = sys.argv[1:]
    parts = [a for a in args if a in ('yes1', 'yes3', 'no1')] or ['yes1', 'yes3', 'no1']
    Ns = [int(a) for a in args if a.isdigit()]
    allok = True
    for part in parts:
        if part == 'yes1':
            for N in (Ns or range(2, 10)): allok &= check_yes('single', N)
        if part == 'yes3':
            for N in (Ns or range(2, 21)): allok &= check_yes('three', N)
        if part == 'no1':
            for N in (Ns or range(10, 15)): allok &= check_no1(N)
    print('ALL CHECKS PASSED' if allok else 'SOME CHECK FAILED')
    sys.exit(0 if allok else 1)

if __name__ == '__main__':
    main()
