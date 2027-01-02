#!/usr/bin/env python3
"""R82 reproduce: exact count of the 8192 channel patterns around the motif S0 = (01, 010, 0101).

For each pattern pi (a subset of the 13 optional channels) the configuration is
omega_pi = R + {(0, right, 1)} + pi, where R = {(01, right, 0), (010, right, 1), cleavage (0101, 2)}.
With t = e^A, N(t) = -e^(A/2) M^pi(A) has entries of degree <= 1 in t:
  N[x, x] = t up(x) + down(x) + ncl(x),
  N[y, x] = -(t #(elongations x -> y) + #(elongations y -> x) + #(cleavage pieces of x equal to y)).
M^pi is Metzler; lambda(M^pi(A)) > 0 iff P(t) = det N(t) < 0, given that the leading 2 x 2 block of M^pi is
always stable (checked below by its two leading minors having non-negative coefficients and a positive constant).
Everything is exact integer polynomial arithmetic; standard library only.
Usage: python3 -I r82_count.py
"""
from itertools import combinations
from math import isqrt

S0 = ["01", "010", "0101"]

def elong(w, side, letter):
    return w + letter if side == "right" else letter + w

R = [("E", "01", "right", "0"), ("E", "010", "right", "1"), ("C", "0101", 2)]
FOOD = [("E", "0", "right", "1"), ("E", "1", "left", "0")]
X = [("E", "01", "right", "1"), ("E", "01", "left", "0"), ("E", "01", "left", "1"),
     ("E", "010", "right", "0"), ("E", "010", "left", "0"), ("E", "010", "left", "1"),
     ("E", "0101", "right", "0"), ("E", "0101", "right", "1"), ("E", "0101", "left", "0"), ("E", "0101", "left", "1"),
     ("E", "101", "left", "0")]
D = ("E", "10", "left", "0")
OPTIONAL = [FOOD[1]] + X + [D]          # 13 channels; FOOD[0] is always present
assert len(OPTIONAL) == 13

def padd(p, q):
    n = max(len(p), len(q))
    return [(p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0) for i in range(n)]
def pmul(p, q):
    r = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            r[i + j] += a * b
    return r
def pneg(p):
    return [-a for a in p]
def trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p

def matrix(omega):
    idx = {w: i for i, w in enumerate(S0)}
    N = [[[0, 0] for _ in range(3)] for _ in range(3)]
    for ch in omega:
        if ch[0] == "E":
            _, w, side, letter = ch
            y = elong(w, side, letter)
            if w in idx:                       # up(w)
                N[idx[w]][idx[w]][1] += 1
            if y in idx:                       # down(y)
                N[idx[y]][idx[y]][0] += 1
            if w in idx and y in idx:
                N[idx[y]][idx[w]][1] -= 1      # a-term: source w -> product y
                N[idx[w]][idx[y]][0] -= 1      # b-term: reverse (terminal cleavage y -> w)
        else:
            _, w, k = ch
            u, v = w[:k], w[k:]
            if w in idx:
                N[idx[w]][idx[w]][0] += 1      # ncl(w)
                for piece in (u, v):
                    if piece in idx:
                        N[idx[piece]][idx[w]][0] -= 1
    return N

def det2(N):
    return padd(pmul(N[0][0], N[1][1]), pneg(pmul(N[0][1], N[1][0])))
def det3(N):
    t1 = pmul(N[0][0], padd(pmul(N[1][1], N[2][2]), pneg(pmul(N[1][2], N[2][1]))))
    t2 = pmul(N[0][1], padd(pmul(N[1][0], N[2][2]), pneg(pmul(N[1][2], N[2][0]))))
    t3 = pmul(N[0][2], padd(pmul(N[1][0], N[2][1]), pneg(pmul(N[1][1], N[2][0]))))
    return trim(padd(padd(t1, pneg(t2)), t3))

def positive_on_halfline(p):
    """Sufficient exact test: all coefficients >= 0 and constant > 0 => p(t) > 0 for every t > 0."""
    return p[0] > 0 and all(c >= 0 for c in p)

n_total = 0
n_never = 0
window = []
for r in range(14):
    for pi in combinations(range(13), r):
        chosen = [OPTIONAL[i] for i in pi]
        omega = R + [FOOD[0]] + chosen
        N = matrix(omega)
        n_total += 1
        m1, m2 = trim(N[0][0]), trim(det2(N))
        assert positive_on_halfline(m1) and positive_on_halfline(m2), (pi, m1, m2)
        P = det3(N)
        if positive_on_halfline(P):
            n_never += 1
        else:
            f = 1 + (FOOD[1] in chosen)
            d = int(D in chosen)
            hasX = any(c in X for c in chosen)
            window.append((f, d, hasX, P))

print("patterns:", n_total)
print("lambda > 0 for no real A (P has non-negative coefficients, P(0) > 0):", n_never)
print("remaining patterns:", len(window))
ok = True
expected = {(1, 0): (1, 2, "2"), (1, 1): (3, 4, "4"), (2, 0): (2, 4, "1 + sqrt 5"), (2, 1): (4, 8, "2 + 2 sqrt 3")}
for f, d, hasX, P in sorted(window):
    e, c = P[0], P[1]
    shape = len(P) == 3 and P[2] == -1
    disc = c * c + 4 * e
    print(f"  f={f} d={d} contains X channel: {hasX}  P(t) = {P[2]} t^2 + {c} t + {e}  (c, e) = ({c}, {e})  c^2 + 4e = {disc}")
    # P = -t^2 + c t + e with e > 0 has exactly one positive root t* = (c + sqrt(c^2 + 4e)) / 2; P(t) < 0 iff t > t*.
    ok &= shape and not hasX and e > 0 and (c, e) == expected[(f, d)][:2]
    print(f"    window (ln t*, infinity), t* = (c + sqrt({disc}))/2 = {expected[(f, d)][2]}")
# the largest threshold is 2 + 2 sqrt 3 (disc 48); compare the others exactly: (c + sqrt disc)/2 <= 2 + 2 sqrt 3
# i.e. sqrt disc <= 4 + 4 sqrt 3 - c; all four sides are checked by squaring non-negative quantities.
for (f, d), (c, e, _) in expected.items():
    disc = c * c + 4 * e
    # sqrt(disc) + c <= 4 + sqrt(48): check with integer arithmetic (sqrt(disc) <= isqrt(disc) + 1, sqrt 48 >= 6)
    ok &= (isqrt(disc) + 1 + c <= 4 + 6) or disc == 48
print("all four windows contain (ln(2 + 2 sqrt 3), infinity):", ok)
print("consistent with the statement (8188 never, 4 with the listed polynomials):", ok and n_never == 8188 and len(window) == 4)

def q(p):
    return (2 * p - p * p) * p ** 3 * (1 - p) ** 11
for p in (0.1, 0.25, 0.3, 0.4, 0.5):
    print(f"q({p}) = (2p - p^2) p^3 (1 - p)^11 = {q(p):.3e}")
