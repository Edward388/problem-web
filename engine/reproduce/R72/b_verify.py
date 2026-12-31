#!/usr/bin/env python3
"""Independent exact verifier for periodic unit-disc coverings with degree >= 2 (B_CHECK, r84).

Written from the coordinates in the exact configuration coordinates only; shares no code with code/.
Method: for each centre p_i, its Voronoi cell among all lattice translates is computed EXACTLY
(Fraction arithmetic, Sutherland-Hodgman clipping of a box by perpendicular-bisector half-planes).
Covering radius^2 = max over cells of max vertex squared distance (cells are convex). Every point of the
plane lies in the Voronoi cell of some centre, so max R^2 <= 1 <=> the closed unit discs cover R^2.
Completeness of the clipping: neighbours with |q - p| > 2 r cannot cut a cell contained in B(p, r);
we use all q within distance RAD and assert 2 * r < RAD afterwards.
Degree: exact count of other centres (translates included) with |q - p|^2 <= rho^2.
Density = k * pi / |det U|. Strip value s(rho) = pi / (rho * (1 + sqrt(1 - rho^2/4))) (derived here:
rows of discs at spacing rho, strip half-width h = sqrt(1 - rho^2/4), row spacing 1 + h); s(1) = 2 pi/(2+sqrt 3).
"""
import sys, json, math, re
from fractions import Fraction as F

RAD = 4  # neighbour radius used in the clipping

def clip(poly, a, b, c):
    """Keep {x : a*x0 + b*x1 <= c}."""
    out = []
    n = len(poly)
    for i in range(n):
        P, Q = poly[i], poly[(i + 1) % n]
        fp = a * P[0] + b * P[1] - c
        fq = a * Q[0] + b * Q[1] - c
        if fp <= 0:
            out.append(P)
        if (fp < 0 < fq) or (fq < 0 < fp):
            t = fp / (fp - fq)
            out.append((P[0] + t * (Q[0] - P[0]), P[1] + t * (Q[1] - P[1])))
    return out

def area(poly):
    s = F(0)
    for i in range(len(poly)):
        x0, y0 = poly[i]; x1, y1 = poly[(i + 1) % len(poly)]
        s += x0 * y1 - x1 * y0
    return abs(s) / 2

def verify(U, P, rho):
    U = [[F(x) for x in row] for row in U]
    u = (U[0][0], U[1][0]); v = (U[0][1], U[1][1])      # basis = columns of U
    pts = [(F(x), F(y)) for x, y in P]
    rho = F(rho)
    k = len(pts)
    det = abs(u[0] * v[1] - u[1] * v[0])
    assert det > 0
    # enumeration bound: |a u + b v| >= smin * |(a, b)|
    g11 = float(u[0]**2 + u[1]**2); g22 = float(v[0]**2 + v[1]**2); g12 = float(u[0]*v[0] + u[1]*v[1])
    tr, dt = g11 + g22, g11 * g22 - g12 * g12
    smin = math.sqrt((tr - math.sqrt(max(tr * tr - 4 * dt, 0))) / 2)
    off = max(math.hypot(float(p[0] - q[0]), float(p[1] - q[1])) for p in pts for q in pts)
    N = int((RAD + off) / smin) + 2
    assert smin * (N + 1) - off > RAD
    maxR2 = F(0); degs = []; tot = F(0); mind2 = None
    for i, p in enumerate(pts):
        near = []
        for j, q in enumerate(pts):
            for a in range(-N, N + 1):
                for b in range(-N, N + 1):
                    if j == i and a == 0 and b == 0:
                        continue
                    x = q[0] + a * u[0] + b * v[0]; y = q[1] + a * u[1] + b * v[1]
                    d2 = (x - p[0])**2 + (y - p[1])**2
                    if d2 <= RAD * RAD:
                        near.append((d2, x, y))
        near.sort()
        mind2 = near[0][0] if mind2 is None else min(mind2, near[0][0])
        degs.append(sum(1 for d2, _, _ in near if d2 <= rho * rho))
        B = 3
        poly = [(p[0] - B, p[1] - B), (p[0] + B, p[1] - B), (p[0] + B, p[1] + B), (p[0] - B, p[1] + B)]
        for d2, x, y in near:
            # |z-p|^2 <= |z-q|^2  <=>  2 (q-p).z <= |q|^2 - |p|^2
            poly = clip(poly, 2 * (x - p[0]), 2 * (y - p[1]), x * x + y * y - p[0]**2 - p[1]**2)
        r2 = max((z[0] - p[0])**2 + (z[1] - p[1])**2 for z in poly)
        assert 4 * r2 < RAD * RAD, "clipping radius too small"
        maxR2 = max(maxR2, r2); tot += area(poly)
    return dict(k=k, det=det, maxR2=maxR2, degs=degs, cells_area_equals_det=(tot == det), mind2=mind2, rho=rho)

def s_float(rho):
    rho = float(rho)
    return math.pi / (rho * (1 + math.sqrt(1 - rho * rho / 4)))

def report(tag, r):
    k, det = r['k'], r['det']
    dens = k * math.pi / float(det)
    cover = r['maxR2'] <= 1
    deg_ok = min(r['degs']) >= 2
    line = f"{tag}: k={k} |det|={float(det):.12f} maxR2={float(r['maxR2']):.12f} cover={cover} degs={r['degs']} deg>=2={deg_ok} " \
           f"cell-areas-sum==|det|:{r['cells_area_equals_det']} min centre dist={math.sqrt(float(r['mind2'])):.6f} density={dens:.9f} s(rho)={s_float(r['rho']):.9f}"
    beats = dens < s_float(r['rho']) - 1e-6
    # exact for every rational rho: k pi/D < pi/(rho (1+h)), h = sqrt(1 - rho^2/4)
    #   <=> k rho h < D - k rho  <=> (D - k rho) > 0 and k^2 rho^2 (1 - rho^2/4) < (D - k rho)^2
    rr = r['rho']; tt = det - k * rr
    ex_s = tt > 0 and k * k * rr * rr * (1 - rr * rr / 4) < tt * tt
    beats = beats and ex_s
    exact = f" EXACT(density < s(rho))={ex_s}"
    if r['rho'] == 1:
        # 6 pi/D < 2 pi/(2+sqrt3)  <=>  D > k(2+sqrt3)/2 ... general k: k pi / D < 2 pi/(2+sqrt3) <=> 2D > k(2+sqrt3)
        #  <=> 2D - 2k > k sqrt3 <=> (2D - 2k) > 0 and (2D - 2k)^2 > 3 k^2
        t = 2 * det - 2 * k
        ex = t > 0 and t * t > 3 * k * k
        exact += f" EXACT(k pi/|det| < 2pi/(2+sqrt3))={ex} |det|={det}"
        beats = beats and ex
    return line + f" beats={beats}" + exact, cover and deg_ok and r['cells_area_equals_det'] and beats

if __name__ == '__main__':
    allok = True
    if sys.argv[1] == 'cert':           # cert rho U_json P_json
        r = verify(json.loads(sys.argv[3]), json.loads(sys.argv[4]), F(sys.argv[2]))
        s, ok = report('given', r); print(s); allok &= ok
    elif sys.argv[1] == 'outs':         # outs file ... : every CERT line with beats=True in B_* outputs
        for fn in sys.argv[2:]:
            rho = F(re.search(r'B_r([0-9.]+)_k', fn).group(1))
            for line in open(fn):
                if line.startswith('CERT') and 'beats=True' in line:
                    U = json.loads(re.search(r' U=(\[\[.*?\]\])', line).group(1))
                    P = json.loads(re.search(r' P=(\[\[.*\]\])', line).group(1))
                    tag = line.split()[1] + ' ' + line.split()[2]
                    s, ok = report(tag, verify(U, P, rho)); print(s); allok &= ok
    print('ALL PASS' if allok else 'SOME FAIL')
