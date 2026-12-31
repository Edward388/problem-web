#!/usr/bin/env python3
"""LE-35 reproduce: Bai, Kumar, Xuan, Yun, Lai, MobiHoc 2006 (DOI 10.1145/1132905.1132921).

Checks that the step in the proof of Lemma 3.4 ("each centre has at least two
neighbours within r_c, hence each Voronoi polygon has area at most A_{k,2}") is
false, on two periodic deployments made of separate triangles of sensors.

Normalisation: sensing radius r_s = 1, communication radius r_c = 1/2.
Python 3 standard library only. All geometry is exact (fractions.Fraction);
only the comparison with the transcendental bound sup_k A_{k,2} uses floats,
with a margin above 0.03.
"""
import itertools
import math
from fractions import Fraction as F

RC2 = F(1, 4)  # r_c^2
ELL2 = F(15, 4)  # squared length of the connection chord l = 2 sin(phi/2) = sqrt(15)/2

PHI = 2 * math.acos(0.25)  # connection angle phi = 2 arccos(r_c / (2 r_s))
SUP_A = math.sin(PHI) + (math.pi - PHI)  # sup_k A_{k,2} <= sin phi + (pi - phi) since sin x <= x


def A_k2(k):
    """Lemma 3.1, case 2 pi / k < phi (every k >= 3 here, since phi > 2 pi / 3)."""
    return math.sin(PHI) + (k - 2) / 2 * math.sin((2 * math.pi - 2 * PHI) / (k - 2))


def d2(a, b):
    return (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2


def lattice_points(motif, u, v, R):
    return [(p[0] + i * u[0] + j * v[0], p[1] + i * u[1] + j * v[1])
            for i in range(-R, R + 1) for j in range(-R, R + 1) for p in motif]


def clip(poly, a, b, c):
    """Part of a convex polygon with a x + b y <= c."""
    out = []
    n = len(poly)
    for i in range(n):
        p, q = poly[i], poly[(i + 1) % n]
        fp = a * p[0] + b * p[1] - c
        fq = a * q[0] + b * q[1] - c
        if fp <= 0:
            out.append(p)
        if (fp < 0 < fq) or (fq < 0 < fp):
            t = fp / (fp - fq)
            out.append((p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])))
    res = []
    for p in out:
        if not res or res[-1] != p:
            res.append(p)
    if len(res) > 1 and res[0] == res[-1]:
        res.pop()
    return res


def voronoi_cell(site, others, box=F(4)):
    x0, y0 = site
    poly = [(x0 - box, y0 - box), (x0 + box, y0 - box), (x0 + box, y0 + box), (x0 - box, y0 + box)]
    for (x1, y1) in others:
        poly = clip(poly, 2 * (x1 - x0), 2 * (y1 - y0), x1 * x1 + y1 * y1 - x0 * x0 - y0 * y0)
    return poly


def area(poly):
    n = len(poly)
    return abs(sum(poly[i][0] * poly[(i + 1) % n][1] - poly[(i + 1) % n][0] * poly[i][1] for i in range(n))) / 2


def deepest_hole(motif, u, v):
    """Exact Voronoi vertices in one fundamental domain: circumcentres of empty-circle triples.
    Returns (number of vertices found, max squared circumradius)."""
    P = lattice_points(motif, u, v, 1)
    A = lattice_points(motif, u, v, 2)
    o = motif[0]
    det = u[0] * v[1] - u[1] * v[0]

    def in_domain(c):
        x, y = c[0] - o[0], c[1] - o[1]
        s = (x * v[1] - y * v[0]) / det
        t = (u[0] * y - u[1] * x) / det
        return 0 <= s < 1 and 0 <= t < 1

    found = set()
    best = F(0)
    for p, q, r in itertools.combinations(P, 3):
        d = 2 * (p[0] * (q[1] - r[1]) + q[0] * (r[1] - p[1]) + r[0] * (p[1] - q[1]))
        if d == 0:
            continue
        pp, qq, rr = p[0] ** 2 + p[1] ** 2, q[0] ** 2 + q[1] ** 2, r[0] ** 2 + r[1] ** 2
        c = ((pp * (q[1] - r[1]) + qq * (r[1] - p[1]) + rr * (p[1] - q[1])) / d,
             (pp * (r[0] - q[0]) + qq * (p[0] - r[0]) + rr * (q[0] - p[0])) / d)
        if not in_domain(c):
            continue
        R2 = d2(c, p)
        if min(d2(c, z) for z in A) < R2:
            continue
        found.add(c)
        best = max(best, R2)
    return len(found), best


def check(name, motif, u, v):
    ok = True

    def report(cond, text):
        nonlocal ok
        print(("PASS " if cond else "FAIL ") + name + ": " + text)
        ok = ok and cond

    n = len(motif)
    det = u[0] * v[1] - u[1] * v[0]
    # 1. each sensor has its two triangle mates within r_c (sensing discs then meet, distance < 2)
    sides = [d2(motif[a], motif[b]) for a, b in itertools.combinations(range(n), 2)]
    report(all(s <= RC2 for s in sides),
           "triangle squared sides " + ", ".join(str(s) for s in sides) + " are all <= r_c^2 = 1/4: every sensor has two connected neighbours")
    # 2. different triangles are farther than r_c apart: the centre graph is a disjoint union of triangles
    far = lattice_points(motif, u, v, 2)
    mind = min(d2(s, p) for s in motif for p in far if p not in motif)
    report(mind > RC2, "min squared distance to another triangle = %s > 1/4: the network is NOT connected (components are triangles)" % mind)
    # 3. exact Voronoi cells (sites within two lattice layers); they tile one period exactly
    cells = []
    for s in motif:
        others = [p for p in far if p != s]
        cells.append(voronoi_cell(s, others))
    areas = [area(c) for c in cells]
    report(sum(areas) == det,
           "exact cell areas sum to the period area %s (so the computed cells are the true Voronoi cells)" % det)
    # 4. coverage: every cell vertex within distance 1 of its site (a convex cell then lies in its sensing disc)
    maxv = max(max(d2(p, s) for p in c) for c, s in zip(cells, motif))
    report(maxv <= 1, "max squared distance from a site to a vertex of its cell = %s = %.6f <= 1: the plane is covered" % (maxv, float(maxv)))
    nv, hole = deepest_hole(motif, u, v)
    report(nv == 2 * n and hole <= 1 and hole == maxv,
           "independent check by empty circles: %d Voronoi vertices per period (= 2n), deepest hole R^2 = %s <= 1" % (nv, hole))
    # 5. areas against Lemma 3.1
    report(all(A_k2(k) <= SUP_A for k in range(3, 200)),
           "A_{k,2} <= sin(phi) + pi - phi = %.5f for k = 3..199 (Lemma 3.1, r_s = 1, r_c = 1/2)" % SUP_A)
    mean = det / n
    report(float(mean) > SUP_A + 0.03,
           "mean cell area = %s = %.6f > sup_k A_{k,2} (some cell exceeds A_{k,2} for its own k)" % (mean, float(mean)))
    for s, c, a in zip(motif, cells, areas):
        k = len(c)
        report(float(a) > A_k2(k) and float(a) > SUP_A,
               "cell of site (%s, %s): %d sides, exact area %.6f > A_{%d,2} = %.6f and > %.5f" % (s[0], s[1], k, float(a), k, A_k2(k), SUP_A))
    # 6. Section 4: no Voronoi edge has length >= l = sqrt(15)/2, so n_i = 0 for every cell
    longest = max(d2(c[i], c[(i + 1) % len(c)]) for c in cells for i in range(len(c)))
    report(longest < ELL2, "longest Voronoi edge = %.6f < l = sqrt(15)/2 = %.6f: n_i = 0 for every cell" % (math.sqrt(longest), math.sqrt(15) / 2))
    dens = n * math.pi / float(det)
    report(dens < math.pi / A_k2(6), "covering density %.5f < pi / A_{6,2} = %.5f (the density the step would force)" % (dens, math.pi / A_k2(6)))
    return ok


def main():
    ok1 = check("Config 1",
                [(F(0), F(0)), (F(1, 2), F(0)), (F(1, 4), F(433, 1000))],
                (F(214, 100), F(0)), (F(818, 1000), F(1568, 1000)))
    ok2 = check("Config 2",
                [(F(0), F(0)), (F(1, 2), F(0)), (F(1, 4), F(43, 100))],
                (F(214, 100), F(0)), (F(78, 100), F(157, 100)))
    print("ALL PASS" if ok1 and ok2 else "SOME CHECK FAILED")


if __name__ == "__main__":
    main()
