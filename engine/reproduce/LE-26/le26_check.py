"""LE-26 reproduce: arXiv:2607.24285v1, Section 3.3.1 (claimed subcritical Hopf bifurcation at E*).
Model (3): x' = r x (1 - x/k) - phi x y / D(x),
           y' = beta phi (x + xi) y / D(x) - d y - c xi phi y^2,   D(x) = 1 + alpha xi + b x + x^2,
at the paper's values (b, c, d, r, k, alpha, beta, xi) = (0.5, 0.1, 0.1, 0.4985, 2.5, 0.5, 0.285, 1.5).
Every interior equilibrium has 0 < x < k and y = (r/phi) Q(x), Q = (1 - x/k) D, with
phi = (d + c xi r Q(x)) D(x) / (beta (x + xi)). On this curve the trace of the Jacobian is r N(x)/D(x),
N(x) = x Q'(x) - c xi Q(x) D(x), which does not involve phi, r, d or beta. A Sturm sequence (exact rational
arithmetic) shows N has no root in [0, k] and is negative there: the trace is negative at every interior
equilibrium for every phi > 0, so no Hopf bifurcation occurs at E* for this parameter set.
An independent floating-point check differentiates the original vector field numerically.
Python 3 standard library only. Run: python3 le26_check.py"""
from fractions import Fraction as Fr


def trim(a):
    a = list(a)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def padd(a, b):
    n = max(len(a), len(b))
    return trim([(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)])


def pmul(a, b):
    r = [Fr(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] += x * y
    return trim(r)


def psc(a, s):
    return trim([s * x for x in a])


def pder(a):
    return trim([i * a[i] for i in range(1, len(a))] or [Fr(0)])


def pev(a, x):
    s = Fr(0)
    for c in reversed(a):
        s = s * x + c
    return s


def prem(a, b):
    a = trim(a)
    while len(a) >= len(b) and any(a):
        f = a[-1] / b[-1]
        s = len(a) - len(b)
        for i in range(len(b)):
            a[i + s] -= f * b[i]
        a = trim(a[:-1]) if len(a) > 1 else a
    return a


def sturm(p):
    s = [trim(p), pder(p)]
    while len(s[-1]) > 1:
        r = prem(s[-2], s[-1])
        if all(c == 0 for c in r):
            break
        s.append(psc(r, -1))
    return s


def variations(s, x):
    v = [pev(q, x) for q in s]
    v = [t for t in v if t != 0]
    return sum(1 for i in range(len(v) - 1) if (v[i] > 0) != (v[i + 1] > 0))


def roots_in(p, a, b):
    """number of distinct real roots of p in (a, b] (Sturm's theorem)"""
    s = sturm(p)
    return variations(s, a) - variations(s, b)


def exact_part(b, c, d, r, k, al, be, xi):
    D = [1 + al * xi, b, Fr(1)]
    Q = pmul([Fr(1), -1 / k], D)
    N = padd(pmul([Fr(0), Fr(1)], pder(Q)), psc(pmul(Q, D), -c * xi))
    print("N(x) coefficients (degree 0 up):", [str(t) for t in N])
    print("distinct real roots of N in (0, k]:", roots_in(N, Fr(0), k))
    print("N(0) =", pev(N, 0), "  N(k/2) =", pev(N, k / 2), "  N(k) =", pev(N, k))
    return N


def float_part(b, c, d, r, k, al, be, xi, n=2000):
    b, c, d, r, k, al, be, xi = map(float, (b, c, d, r, k, al, be, xi))
    D = lambda x: 1 + al * xi + b * x + x * x

    def field(x, y, phi):
        return (r * x * (1 - x / k) - phi * x * y / D(x),
                be * phi * (x + xi) * y / D(x) - d * y - c * xi * phi * y * y)

    best = -1e9
    for i in range(1, n):
        x = k * i / n
        Q = (1 - x / k) * D(x)
        phi = (d + c * xi * r * Q) * D(x) / (be * (x + xi))
        y = r * Q / phi
        hstep = 1e-6
        fx = (field(x + hstep, y, phi)[0] - field(x - hstep, y, phi)[0]) / (2 * hstep)
        gy = (field(x, y + hstep, phi)[1] - field(x, y - hstep, phi)[1]) / (2 * hstep)
        best = max(best, fx + gy)
    print("float check: largest Jacobian trace over %d interior equilibria (finite differences): %.4f" % (n - 1, best))


if __name__ == "__main__":
    base = dict(b=Fr(1, 2), c=Fr(1, 10), d=Fr(1, 10), k=Fr(5, 2), al=Fr(1, 2), be=Fr(57, 200), xi=Fr(3, 2))
    for r in (Fr(997, 2000), Fr(1, 2)):
        print("r =", r, "(b, c, d, k, alpha, beta, xi) = (0.5, 0.1, 0.1, 2.5, 0.5, 0.285, 1.5)")
        N = exact_part(r=r, **base)
        float_part(r=r, **base)
    print("conclusion: trace < 0 at every interior equilibrium for every phi > 0; no Hopf point at E*")
