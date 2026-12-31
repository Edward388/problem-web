#!/usr/bin/env python3
"""Reproduce check for H-CONN-COVER (standard library only).

1. Strip value s(rho) = 2 pi / (rho (2 + sqrt(4 - rho^2))): the strip lattice (rows of centres at
   step rho, row distance 1 + sqrt(1 - rho^2/4), rows shifted by rho/2) covers the plane with
   covering radius exactly 1, has density s(rho), every centre has two others within rho, and its
   graph G_rho is NOT connected (rows are farther apart than rho). Checked in 60-digit decimals.
2. One connected periodic configuration (rho = 3/2, six centres per cell, from the search):
   exact rational check that the unit discs cover the plane (every Voronoi cell lies in its unit
   disc), that G_rho is connected, and that its density is above s(3/2) (consistent with (A)).
3. The rho = 1 configuration with every centre of degree >= 2 and density below
   2 pi/(2 + sqrt 3) (part (B); bears on Bhattacharya-Mondal Problem 1.6): same exact checks.
Run: python3 -I check_conn_cover.py
"""
from fractions import Fraction as F
from decimal import Decimal as D, getcontext
import math

getcontext().prec = 60
PI = D("3.14159265358979323846264338327950288419716939937510582097494")

def dsqrt(x):
    return D(x).sqrt()

def strip_check(rho):
    rho = D(rho)
    h = 1 + dsqrt(1 - rho * rho / 4)
    s_formula = 2 * PI / (rho * (2 + dsqrt(4 - rho * rho)))
    s_lattice = PI / (rho * h)              # one centre per cell of area rho * h
    # Delaunay triangle (0,0), (rho,0), (rho/2,h): circumcentre (rho/2, y0), y0 = h - 1
    y0 = h - 1
    r_base = (rho / 2) ** 2 + y0 ** 2       # squared distance to (0,0)
    r_apex = (h - y0) ** 2                  # squared distance to the apex
    inter = (rho / 2) ** 2 + h ** 2         # squared distance between neighbouring rows
    ok = (abs(s_formula - s_lattice) < D("1e-50") and abs(r_base - 1) < D("1e-50")
          and abs(r_apex - 1) < D("1e-50") and inter > rho * rho and h > rho / 2)
    return s_formula, ok

def voronoi_inside_unit(U, P):
    """Exact: every Voronoi cell of the periodic set lies in the closed unit disc of its centre.
    Uses neighbours from a 5x5 block of cells (fewer neighbours give a larger cell, so the test
    is sound); starts from the square of half-width 2 around the centre, so a vertex from the
    starting square would fail the test."""
    u = (U[0][0], U[1][0]); v = (U[0][1], U[1][1])   # basis vectors = COLUMNS of U
    pts = [(p[0] + i * u[0] + j * v[0], p[1] + i * u[1] + j * v[1])
           for i in range(-2, 3) for j in range(-2, 3) for p in P]
    worst = F(0)
    for c in P:
        poly = [(c[0] - 2, c[1] - 2), (c[0] + 2, c[1] - 2), (c[0] + 2, c[1] + 2), (c[0] - 2, c[1] + 2)]
        for q in pts:
            if q == c:
                continue
            # keep x with |x - c|^2 <= |x - q|^2 : 2 x.(q - c) <= |q|^2 - |c|^2
            a = 2 * (q[0] - c[0]); b = 2 * (q[1] - c[1])
            r = q[0] ** 2 + q[1] ** 2 - c[0] ** 2 - c[1] ** 2
            new = []
            n = len(poly)
            for k in range(n):
                x1, y1 = poly[k]; x2, y2 = poly[(k + 1) % n]
                f1 = a * x1 + b * y1 - r; f2 = a * x2 + b * y2 - r
                if f1 <= 0:
                    new.append((x1, y1))
                if (f1 < 0 < f2) or (f2 < 0 < f1):
                    t = f1 / (f1 - f2)
                    new.append((x1 + t * (x2 - x1), y1 + t * (y2 - y1)))
            poly = new
        for (x, y) in poly:
            worst = max(worst, (x - c[0]) ** 2 + (y - c[1]) ** 2)
    return worst

def graph_info(U, P, rho):
    """Exact: min degree in G_rho, and whether the infinite periodic graph is connected
    (quotient connected and cycle translations generating Z^2)."""
    u = (U[0][0], U[1][0]); v = (U[0][1], U[1][1]); k = len(P); r2 = rho * rho
    edges = []
    for a in range(k):
        for b in range(k):
            for i in range(-3, 4):
                for j in range(-3, 4):
                    if a == b and i == 0 and j == 0:
                        continue
                    x = P[b][0] + i * u[0] + j * v[0] - P[a][0]
                    y = P[b][1] + i * u[1] + j * v[1] - P[a][1]
                    if x * x + y * y <= r2:
                        edges.append((a, b, i, j))
    deg = [sum(1 for e in edges if e[0] == a) for a in range(k)]
    off = {0: (0, 0)}; stack = [0]; gens = []
    while stack:
        a = stack.pop()
        for (x, b, i, j) in edges:
            if x != a:
                continue
            o = (off[a][0] + i, off[a][1] + j)
            if b not in off:
                off[b] = o; stack.append(b)
            else:
                gens.append((o[0] - off[b][0], o[1] - off[b][1]))
    quotient_conn = len(off) == k
    g = 0
    for p in gens:
        for q in gens:
            g = math.gcd(g, abs(p[0] * q[1] - p[1] * q[0]))
    return min(deg), quotient_conn and g == 1

def config(name, U, P, rho, mode):
    U = [[F(x) for x in row] for row in U]; P = [[F(x) for x in p] for p in P]
    det = abs(U[0][0] * U[1][1] - U[0][1] * U[1][0])
    dens = len(P) * math.pi / float(det)
    s = float(strip_check(rho)[0])
    worst = voronoi_inside_unit(U, P)
    mindeg, conn = graph_info(U, P, F(rho))
    covers = worst <= 1
    print(f"{name}: rho = {rho}, k = {len(P)}, density = {dens:.9f}, s(rho) = {s:.9f}")
    print(f"  max |vertex - centre|^2 over Voronoi cells = {float(worst):.12f} (exact <= 1: {covers})")
    print(f"  min degree in G_rho = {mindeg}; G_rho connected = {conn}")
    if mode == "A":
        ok = covers and conn and dens > s
        print(f"  connected covering, density above s(rho) (consistent with (A)): {ok}")
    else:
        ok = covers and mindeg >= 2 and dens < s
        print(f"  degree >= 2 covering with density below s(rho) (part (B) at this rho): {ok}")
    return ok

def main():
    allok = True
    print("1. Strip value s(rho)")
    for rho in ["0.5", "0.6", "0.7", "0.8", "0.9", "1", "1.2", "1.5", "1.7"]:
        s, ok = strip_check(rho)
        print(f"  rho = {rho}: s = {float(s):.9f}  strip covers with radius 1, degree 2, not connected: {ok}")
        allok &= ok
    s1 = strip_check("1")[0]; target = 2 * PI / (2 + dsqrt(3))
    e1 = abs(s1 - target) < D("1e-50")
    print(f"  s(1) = 2 pi/(2 + sqrt 3) = {float(target):.9f}: {e1}")
    r3 = dsqrt(3); sk = 2 * PI / (r3 * (2 + dsqrt(4 - r3 * r3)))
    e2 = abs(sk - 2 * PI / dsqrt(27)) < D("1e-50")
    print(f"  s(sqrt 3) = 2 pi/sqrt 27 (Kershner) = {float(sk):.9f}: {e2}")
    allok &= e1 and e2
    print("2. Connected configuration (search output A_r1.50_k6, start 264)")
    UA = [["1833247725623/1000000000000", "-8813670499/31250000000"], ["0", "7983121185967/1000000000000"]]
    PA = [["0", "0"], ["176274475437/500000000000", "781131728589/200000000000"],
          ["176274475437/500000000000", "41399793781/6250000000"], ["775605134827/500000000000", "329050801497/62500000000"],
          ["634586406843/500000000000", "543661672403/200000000000"], ["634586406843/1000000000000", "1359154181007/1000000000000"]]
    allok &= config("A, rho = 3/2", UA, PA, "1.5", "A")
    print("3. Degree >= 2 configuration at rho = 1 (search output B_r1.00_k6, start 158)")
    UB = [["2564985178803/1000000000000", "25589/100000000000"], ["0", "548932807831/125000000000"]]
    PB = [["0", "0"], ["718302269137/1000000000000", "339146242439/200000000000"],
          ["216506405941/250000000000", "243216400153/62500000000"], ["2564985364603/1000000000000", "105983201989/31250000000"],
          ["158432763701/100000000000", "239146230399/200000000000"], ["15843277071/10000000000", "439146230199/200000000000"]]
    allok &= config("B, rho = 1", UB, PB, "1", "B")
    print("ALL CHECKS PASSED" if allok else "SOME CHECK FAILED")

if __name__ == "__main__":
    main()
