#!/usr/bin/env python3
"""Reproduce the lattice checks U1 (Q-cell covered fraction) and U3 (Voronoi-edge functional J)
for the conjecture H-QCELL-TRI on a smaller grid. Python 3 standard library only.

Unit-area lattices L(tau) with basis (1, 0), (a, b) scaled by 1/sqrt(b), tau = a + i b in the
modular fundamental domain (0 <= a <= 1/2, a^2 + b^2 >= 1); a -> -a is a mirror image.
T (a = 1/2, b = sqrt(3)/2) is a grid point.

U1: eta_Q(L, rho) = area of Q_0(rho) = intersection over the nonzero y in L of the Apollonius disks
    {z : |z - y| >= rho |z|} (unit area, so the covered fraction is this area). Exact area by
    Green's theorem on the circle arcs that bound the intersection; a second method (polar
    integral 1/2 int r(theta)^2 dtheta, midpoint rule) is run at T and at the best far lattice.
U3: J(L) = sum over the edges e of the Voronoi cell of 0 of int_e |s|^2 ds / |y_e|, divided by
    the cell area (exact Simpson rule for the quadratic integrand).
Prediction checked: T is the unique maximiser of eta_Q for every rho in RHOS, and the unique
minimiser of J, with J(T) = 10/9 and J(square) = 4/3. "Far" means |tau - T| > 0.05.

Usage: python3 -I qcell_lattice_check.py [grid_step]      (default 0.05; the engine used 0.01)
"""
import math, sys

RHOS = [1.1, 1.2, 1.5, 2.0, 3.0, 6.0, 20.0]
TAU_T = (0.5, math.sqrt(3.0) / 2.0)


def basis(a, b):
    s = 1.0 / math.sqrt(b)
    return (1.0 * s, 0.0), (a * s, b * s)


def lattice_vectors(B, rad):
    (p, q), (r, t) = B
    n = int(rad / min(math.hypot(p, q), math.hypot(r, t))) + 3
    out = []
    for i in range(-n, n + 1):
        for j in range(-n, n + 1):
            if i == 0 and j == 0:
                continue
            x, y = i * p + j * r, i * q + j * t
            if math.hypot(x, y) <= rad:
                out.append((x, y))
    return out


def clip(poly, y):
    """Keep the part of the polygon with <z, y> <= |y|^2 / 2."""
    c = (y[0] * y[0] + y[1] * y[1]) / 2.0
    out = []
    n = len(poly)
    for k in range(n):
        P, Q = poly[k], poly[(k + 1) % n]
        fp = P[0] * y[0] + P[1] * y[1] - c
        fq = Q[0] * y[0] + Q[1] * y[1] - c
        if fp <= 0:
            out.append(P)
        if (fp < 0 < fq) or (fq < 0 < fp):
            s = fp / (fp - fq)
            out.append((P[0] + s * (Q[0] - P[0]), P[1] + s * (Q[1] - P[1])))
    return out


def voronoi_cell(B):
    L = 4.0 * max(math.hypot(*B[0]), math.hypot(*B[1]))
    poly = [(-L, -L), (L, -L), (L, L), (-L, L)]
    ys = lattice_vectors(B, 2.0 * L)
    for y in sorted(ys, key=lambda v: v[0] * v[0] + v[1] * v[1]):
        poly = clip(poly, y)
    return poly, ys


def poly_area(P):
    return 0.5 * sum(P[k][0] * P[(k + 1) % len(P)][1] - P[(k + 1) % len(P)][0] * P[k][1] for k in range(len(P)))


def J_lattice(B):
    poly, ys = voronoi_cell(B)
    near = [y for y in ys if math.hypot(*y) <= 2.0 * max(math.hypot(*v) for v in poly) + 1e-9]
    tot = 0.0
    n = len(poly)
    for k in range(n):
        P, Q = poly[k], poly[(k + 1) % n]
        Lg = math.hypot(Q[0] - P[0], Q[1] - P[1])
        if Lg < 1e-14:
            continue
        M = ((P[0] + Q[0]) / 2.0, (P[1] + Q[1]) / 2.0)
        ye = min(near, key=lambda y: abs(M[0] * y[0] + M[1] * y[1] - (y[0] ** 2 + y[1] ** 2) / 2.0))
        f = lambda z: z[0] * z[0] + z[1] * z[1]
        tot += Lg * (f(P) + 4.0 * f(M) + f(Q)) / 6.0 / math.hypot(*ye)
    return tot / poly_area(poly)


def disks(B, rho):
    poly, _ = voronoi_cell(B)
    RV = max(math.hypot(*v) for v in poly)
    s = rho * rho - 1.0
    # a disk with |y| >= 2 R_V contains Q_0 (Q_0 lies in the ball of radius 2 R_V / (1 + rho)), so it is inactive
    return [((-y[0] / s, -y[1] / s), rho * math.hypot(*y) / s) for y in lattice_vectors(B, 2.0 * RV + 1e-9)]


def eta_green(B, rho):
    D = disks(B, rho)
    area = 0.0
    for i, (c, r) in enumerate(D):
        angs = []
        for j, (c2, r2) in enumerate(D):
            if j == i:
                continue
            dx, dy = c2[0] - c[0], c2[1] - c[1]
            dd = math.hypot(dx, dy)
            if dd >= r + r2 or dd <= abs(r - r2) or dd < 1e-14:
                continue
            x = (dd * dd + r * r - r2 * r2) / (2.0 * dd)
            h = math.sqrt(max(r * r - x * x, 0.0))
            base, w = math.atan2(dy, dx), math.atan2(h, x)
            angs += [(base - w) % (2 * math.pi), (base + w) % (2 * math.pi)]
        if not angs:
            continue  # a whole circle is never on the boundary here (several disks always cut each other)
        angs.sort()
        angs.append(angs[0] + 2 * math.pi)
        for t1, t2 in zip(angs[:-1], angs[1:]):
            if t2 - t1 < 1e-15:
                continue
            tm = 0.5 * (t1 + t2)
            p = (c[0] + r * math.cos(tm), c[1] + r * math.sin(tm))
            if all(math.hypot(p[0] - c2[0], p[1] - c2[1]) <= r2 + 1e-12 for j, (c2, r2) in enumerate(D) if j != i):
                area += 0.5 * (r * r * (t2 - t1) + r * c[0] * (math.sin(t2) - math.sin(t1))
                               - r * c[1] * (math.cos(t2) - math.cos(t1)))
    return area


def eta_polar(B, rho, N=20000):
    D = disks(B, rho)
    tot = 0.0
    for k in range(N):  # central symmetry: integrate over [0, pi) and double
        th = (k + 0.5) * math.pi / N
        u = (math.cos(th), math.sin(th))
        rmin = float('inf')
        for c, r in D:
            uc = u[0] * c[0] + u[1] * c[1]
            t = uc + math.sqrt(uc * uc - (c[0] ** 2 + c[1] ** 2) + r * r)
            rmin = min(rmin, t)
        tot += rmin * rmin
    return tot * (math.pi / N)  # 2 * (1/2) * sum r^2 dtheta


def grid(step):
    pts = []
    na = int(round(0.5 / step))
    for ia in range(na + 1):
        a = round(ia * step, 10)
        b0 = math.sqrt(1.0 - a * a)
        pts.append((a, b0))
        m = int(math.floor(b0 / step)) + 1
        while m * step <= 2.0 + 1e-12:
            if m * step > b0 + 1e-12:
                pts.append((a, round(m * step, 10)))
            m += 1
    return pts


def main():
    step = float(sys.argv[1]) if len(sys.argv) > 1 else 0.05
    G = grid(step)
    print(f"grid: {len(G)} unit-area lattices, step {step}, a in [0, 1/2], b from the arc to 2.0; rho in {RHOS}")
    far = lambda t: math.hypot(t[0] - TAU_T[0], t[1] - TAU_T[1]) > 0.05
    ok = True
    BT = basis(*TAU_T)
    # U3
    JT, JS = J_lattice(BT), J_lattice(basis(0.0, 1.0))
    Jv = {t: J_lattice(basis(*t)) for t in G}
    tmin = min(Jv, key=Jv.get)
    fmJ = min(v for t, v in Jv.items() if far(t)) - JT
    print(f"U3: J(T) = {JT:.15f} (10/9 = {10/9:.15f}); J(square) = {JS:.15f} (4/3); argmin tau = {tmin}; far margin {fmJ:.3e}")
    if abs(JT - 10 / 9) > 1e-12 or abs(JS - 4 / 3) > 1e-12 or tmin != TAU_T or fmJ <= 0:
        ok = False
        print("U3: FAIL")
    # U1
    for rho in RHOS:
        ev = {t: eta_green(basis(*t), rho) for t in G}
        tmax = max(ev, key=ev.get)
        tfar = max((t for t in G if far(t)), key=lambda t: ev[t])
        marg = ev[TAU_T] - ev[tfar]
        eT2 = eta_polar(BT, rho)
        ef2 = eta_polar(basis(*tfar), rho)
        err = max(abs(eT2 - ev[TAU_T]), abs(ef2 - ev[tfar]))
        verdict = "YES" if (tmax == TAU_T and marg > 10 * err) else ("UNDECIDED" if marg > 0 else "NO")
        print(f"U1 rho={rho}: eta_Q(T) = {ev[TAU_T]:.10f}; argmax tau = {tmax}; best far tau = {tfar} margin {marg:.3e}; "
              f"two-method error {err:.1e}; {verdict}")
        if verdict != "YES":
            ok = False
    print("ALL CHECKS PASSED" if ok else "SOME CHECK DID NOT PASS")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
