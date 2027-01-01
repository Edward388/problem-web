#!/usr/bin/env python3
"""R73 numerical sanity check (Python 3 standard library only).

Not part of the proof. It tests the lattice (Nystrom) analogue of Claim 1, which the same proof covers exactly:
for cells of width h and a log-concave density k, the matrix M_A[i][j] = h * k((i - j) h) on a set A of m cells
satisfies tr(M_A^n) <= tr(M_I^n) (n = 2..6) and rho(M_A) <= rho(M_I), where I is m consecutive cells.
It then shows the converse numerically: for a continuous bimodal (not log-concave) density, two short pieces at the
right distance beat the interval of the same total length.
"""
import math
import random

def matmul(a, b):
    m = len(a)
    bt = list(zip(*b))
    return [[sum(x * y for x, y in zip(row, col)) for col in bt] for row in a]

def traces(M, nmax):
    out = []
    P = M
    for n in range(2, nmax + 1):
        P = matmul(P, M)
        out.append(sum(P[i][i] for i in range(len(M))))
    return out

def spectral_radius(M, iters=1000):
    # power iteration on a nonnegative matrix with positive diagonal (aperiodic); returns the Perron root
    m = len(M)
    v = [1.0] * m
    lam = 0.0
    for _ in range(iters):
        w = [sum(M[i][j] * v[j] for j in range(m)) for i in range(m)]
        s = sum(w)
        if s == 0.0:
            return 0.0
        lam = s / sum(v)
        v = [x / s for x in w]
    return lam

def build(k, cells, h):
    return [[h * k((i - j) * h) for j in cells] for i in cells]

# log-concave kernels, none of them even (drift or skew)
def laplace_asym(c, l1, l2):
    # density: l1 l2/(l1+l2) * exp(-l1 (u-c)) for u > c, exp(l2 (u-c)) for u < c
    z = l1 * l2 / (l1 + l2)
    return lambda u: z * (math.exp(-l1 * (u - c)) if u >= c else math.exp(l2 * (u - c)))

def gauss(c, s):
    return lambda u: math.exp(-(u - c) ** 2 / (2 * s * s)) / (s * math.sqrt(2 * math.pi))

def gamma2(c, th):
    # Gamma(shape 2, scale th) shifted to start at c: one-sided, log-concave
    return lambda u: ((u - c) / th ** 2) * math.exp(-(u - c) / th) if u > c else 0.0

def gumbel(c, b):
    return lambda u: math.exp(-((u - c) / b) - math.exp(-(u - c) / b)) / b

def logistic(c, s):
    def f(u):
        z = math.exp(-abs(u - c) / s)
        return z / (s * (1 + z) ** 2)
    return f

KERNELS = [
    ("asymmetric Laplace, c=0.7, rates 1 and 3", laplace_asym(0.7, 1.0, 3.0)),
    ("Gaussian, drift c=1.5, sigma=1", gauss(1.5, 1.0)),
    ("Gamma(2, 0.8) starting at c=-1 (one-sided)", gamma2(-1.0, 0.8)),
    ("Gumbel, c=0.4, b=1.2 (skewed)", gumbel(0.4, 1.2)),
    ("logistic, drift c=-2, s=0.6", logistic(-2.0, 0.6)),
]

def main():
    rng = random.Random(20270101)
    h, m, window, nsets, nmax = 0.25, 10, 24, 30, 6
    tol = 1e-10
    allok = True
    print("Part 1: lattice analogue of Claim 1, h=%.2f, m=%d cells, sets inside a window of %d cells, %d random sets plus %d one-gap sets per kernel"
          % (h, m, window, nsets, m - 1))
    for name, k in KERNELS:
        I = list(range(m))
        MI = build(k, I, h)
        tI = traces(MI, nmax)
        rI = spectral_radius(MI)
        worst_t, worst_r = -1e9, -1e9
        sets = [sorted(rng.sample(range(window), m)) for _ in range(nsets)]
        # near-interval sets: one gap of one cell at every inner position (closest competitors)
        sets += [list(range(p)) + list(range(p + 1, m + 1)) for p in range(1, m)]
        for A in sets:
            MA = build(k, A, h)
            tA = traces(MA, nmax)
            rA = spectral_radius(MA)
            for x, y in zip(tA, tI):
                worst_t = max(worst_t, (x - y) / max(y, 1e-300))
            worst_r = max(worst_r, (rA - rI) / max(rI, 1e-300))
        ok = worst_t <= tol and worst_r <= 1e-8
        allok &= ok
        print("  %-45s rho(interval)=%.10f  max rel. excess of a set over the interval: traces %.2e, rho %.2e  %s"
              % (name, rI, worst_t, worst_r, "OK" if ok else "FAIL"))

    print("Part 2: converse (Claim 2) for a continuous density that is not log-concave")
    def bimodal(u):
        return 0.5 * gauss(-1.5, 0.3)(u) + 0.5 * gauss(1.5, 0.3)(u)
    v, d = 0.0, 1.5
    print("  g = (N(-1.5, 0.3^2) + N(1.5, 0.3^2))/2; midpoint failure at v=0, d=1.5: g(v)^2=%.3e < g(v-d) g(v+d)=%.3e"
          % (bimodal(v) ** 2, bimodal(v - d) * bimodal(v + d)))
    hh, eps = 0.01, 0.1
    n = int(round(eps / hh))
    off = int(round(d / hh))
    interval = list(range(2 * n))
    two = list(range(n)) + [off + i for i in range(n)]
    rI = spectral_radius(build(bimodal, interval, hh))
    rA = spectral_radius(build(bimodal, two, hh))
    ok2 = rA > 10 * rI
    allok &= ok2
    print("  drift c=-v=0, total length a=%.1f (Nystrom step %.2f): interval [0, a]: rho=%.4e; [0, %.1f] U [%.1f, %.1f]: rho=%.4e  %s"
          % (2 * eps, hh, rI, eps, d, d + eps, rA, "two pieces win" if ok2 else "FAIL"))
    print("ALL PASS" if allok else "SOME CHECK FAILED")

if __name__ == "__main__":
    main()
