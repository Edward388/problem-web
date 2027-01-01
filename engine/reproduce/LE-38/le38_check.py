#!/usr/bin/env python3
"""LE-38 check: the shape parameter h of Burghardt and Kubaczka (1996) is not in [0, 2]
for all simply connected pellets under the paper's own rule for the characteristic dimension R.

Definitions used (paper, Sec. 2-3): h = R F / V - 1 (Eq. (31)), F = external surface, V = volume.
R: of three mutually perpendicular pellet dimensions take the smallest; R is half of the largest
width of the pellet measured along that direction (p. 68).

Lemma A (any reading of R, convex pellets): the longest chord of K parallel to u is the radial
function of the difference body K - K, whose support function is the width w_K; hence every
longest chord is at least the minimal width w_min, and R >= w_min / 2 for every choice of frame.
Since h increases with R, h >= (w_min / 2) F / V - 1.

Python 3 with numpy only. Runs in well under a second.
"""
import math
import numpy as np

ok_all = True


def check(cond, msg):
    global ok_all
    print(("PASS " if cond else "FAIL ") + msg)
    ok_all = ok_all and bool(cond)


def h_of(R, F, V):
    return R * F / V - 1.0


def fib_dirs(n):
    i = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * i / n)
    th = math.pi * (1 + 5 ** 0.5) * i
    return np.stack([np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)], axis=1)


# Sanity: the paper's reference shapes
r = 1.0
check(abs(h_of(r, 4 * math.pi * r**2, 4 / 3 * math.pi * r**3) - 2) < 1e-12, "sphere: R = radius, h = 2 (paper: h = 2)")
check(abs(h_of(0.5, 6.0, 1.0) - 2) < 1e-12, "cube (edge 1): R = 1/2, h = 2")
# infinite cylinder per unit length: F = 2 pi r, V = pi r^2
check(abs(h_of(r, 2 * math.pi * r, math.pi * r**2) - 1) < 1e-12, "infinite cylinder: R = radius, h = 1 (paper: h = 1)")
# slab of thickness 2a per unit area: F = 2, V = 2a, R = a
check(abs(h_of(0.5, 2.0, 1.0) - 0) < 1e-12, "infinite slab: R = half-thickness, h = 0 (paper: h = 0)")

# 1. Regular tetrahedron, edge 1
P = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / (2 * math.sqrt(2))
edges = [np.linalg.norm(P[i] - P[j]) for i in range(4) for j in range(i + 1, 4)]
check(max(abs(e - 1) for e in edges) < 1e-12, "tetrahedron vertices: all six edges have length 1")
V = abs(np.linalg.det(np.array([P[1] - P[0], P[2] - P[0], P[3] - P[0]]))) / 6
F = 4 * math.sqrt(3) / 4
check(abs(V - 1 / (6 * math.sqrt(2))) < 1e-12, "V = 1/(6 sqrt 2) = %.6f, F = sqrt 3 = %.6f" % (V, F))
D = fib_dirs(200000)
proj = D @ P.T
widths = proj.max(axis=1) - proj.min(axis=1)
w_num = widths.min()
w_min = 1 / math.sqrt(2)
# exact minimal width of a polytope: attained at a facet-vertex or an edge-edge antipodal pair
cands = []
for i in range(4):
    f = [P[j] for j in range(4) if j != i]
    n = np.cross(f[1] - f[0], f[2] - f[0]); n /= np.linalg.norm(n)
    cands.append(abs((P[i] - f[0]) @ n))
E = [(i, j) for i in range(4) for j in range(i + 1, 4)]
for (a, b) in E:
    for (c, d) in E:
        n = np.cross(P[b] - P[a], P[d] - P[c])
        if np.linalg.norm(n) < 1e-12:
            continue
        n /= np.linalg.norm(n)
        pr = P @ n
        cands.append(pr.max() - pr.min())
w_exact = min(cands)
check(abs(w_exact - w_min) < 1e-12, "exact minimal width (facet-vertex and edge-edge pairs) = %.6f = 1/sqrt 2" % w_exact)
check(w_num >= w_min - 1e-12, "sampled minimal width over 200000 directions = %.6f >= 1/sqrt 2" % w_num)
m1 = (P[0] + P[1]) / 2
m2 = (P[2] + P[3]) / 2
u = (m1 - m2) / np.linalg.norm(m1 - m2)
w_u = (P @ u).max() - (P @ u).min()
check(abs(np.linalg.norm(m1 - m2) - w_min) < 1e-12 and abs(w_u - w_min) < 1e-12,
      "the segment joining midpoints of opposite edges lies in K, has length 1/sqrt 2 = width along it: R = 1/(2 sqrt 2) is attained")
h_tet = h_of(w_min / 2, F, V)
check(abs(h_tet - (3 * math.sqrt(3) - 1)) < 1e-12 and h_tet > 2,
      "tetrahedron: h >= 3 sqrt 3 - 1 = %.6f > 2 for every choice of R allowed by the rule (Lemma A)" % h_tet)
check(abs(3 * V / F - 1 / (2 * math.sqrt(6))) < 1e-12,
      "tetrahedron: 3V/F = inradius = %.6f < R_min = %.6f (h <= 2 would need R <= 3V/F)" % (3 * V / F, w_min / 2))

# 2. Circular cone, base radius 1, height H
def cone_points(H, n=2000):
    t = np.linspace(0, 2 * math.pi, n, endpoint=False)
    base = np.stack([np.cos(t), np.sin(t), np.zeros(n)], axis=1)
    return np.vstack([base, [[0, 0, H]]])

D2 = fib_dirs(50000)


def cone_width_exact_min(H):
    # width of the cone at angle a from the axis: max(2 sin a, sin a + H cos a), a in [0, pi/2]
    a = np.linspace(0, math.pi / 2, 200001)
    return np.maximum(2 * np.sin(a), np.sin(a) + H * np.cos(a)).min()
print("     H      h (axis in frame)   minimal width   h lower bound (any frame, Lemma A)")
for H in [0.05, 0.2, 0.5, 1.0, 1.5, 2.0, 5.0, 20.0]:
    Vc = math.pi * H / 3
    Fc = math.pi * (1 + math.sqrt(1 + H * H))
    # frame containing the axis: dimensions H (axis) and 2 (diameters); longest chord along axis = H
    R_axis = min(H, 2.0) / 2
    h_axis = h_of(R_axis, Fc, Vc)
    pr = D2 @ cone_points(H).T
    w_samp = (pr.max(axis=1) - pr.min(axis=1)).min()
    wmin = cone_width_exact_min(H)
    check(w_samp >= wmin - 1e-9, "cone H = %g: sampled minimal width %.6f >= exact formula %.6f" % (H, w_samp, wmin))
    h_low = h_of(wmin / 2, Fc, Vc)
    print("  %6.2f   %.6f            %.6f        %.6f" % (H, h_axis, wmin, h_low))
    check(h_axis > 2, "cone H = %g: h = %.6f > 2 with the axis as one of the three directions" % (H, h_axis))
    if H <= 1:
        check(abs(wmin - H) < 1e-12 and h_low > 2,
              "cone H = %g <= 1: minimal width = H, so h > 2 under every reading of R" % H)
H = 1.0
check(abs(h_of(0.5, math.pi * (1 + math.sqrt(2)), math.pi / 3) - (0.5 + 1.5 * math.sqrt(2))) < 1e-12,
      "cone H = 1: h = 1/2 + (3/2) sqrt 2 = %.6f" % (0.5 + 1.5 * math.sqrt(2)))
# closed form for H <= 2: h = 1/2 + (3/2) sqrt(1 + H^2) > 2 for H > 0
Hs = np.linspace(1e-4, 2, 20001)
hs = 0.5 + 1.5 * np.sqrt(1 + Hs**2)
check(hs.min() > 2, "closed form h = 1/2 + (3/2) sqrt(1 + H^2) > 2 on (0, 2]; -> 2 as H -> 0")
# for H >= 2 (R = 1): h = 3 (1 + sqrt(1 + H^2))/H - 1 > 3 H/H - 1 = 2
Hs = np.linspace(2, 1e4, 20001)
hs = 3 * (1 + np.sqrt(1 + Hs**2)) / Hs - 1
check(hs.min() > 2, "closed form h = 3 (1 + sqrt(1 + H^2))/H - 1 > 2 for H >= 2; -> 2 as H -> infinity")

print("ALL PASS" if ok_all else "SOME CHECK FAILED")
