# Singh et al., arXiv:2504.11757v1, Theorem 2.1: does rho(W) < 1/L give the echo state property? (2026-12-28).
# Run: python3 literr_singh_iterate.py (standard library only, a few seconds).
"""Method B (independent, floating point): forward iteration of x_{t+1} = tanh(W x_t), zero input, b = 0, for the
2-dim (Fig. 6) and 4-dim (Eq. 6) matrices of Yildiz, Jaeger and Kiebel 2012. Shows two trajectories with the same
(zero) input whose distance does not tend to 0, although rho(W) < 1 = 1/L for tanh."""
import math, cmath, random
W2 = [[0, 10], [-0.012, 1.1]]
W4 = [[0, 1.95, 3.3, 1.56], [0, -0.47, -1.38, 1.3], [0, 0, 0, 1.95], [0.23, 0.67, -1.13, 0]]
def mv(W, x): return [sum(w * xi for w, xi in zip(row, x)) for row in W]
def step(W, x): return [math.tanh(v) for v in mv(W, x)]
def norm(x): return math.sqrt(sum(v * v for v in x))
def mm(A, B): return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]
def charpoly(W):
    """Coefficients c_0..c_n of det(z I - W) (c_n = 1), by the Faddeev-LeVerrier recursion."""
    n = len(W); I = [[float(i == j) for j in range(n)] for i in range(n)]
    M = [[0.0] * n for _ in range(n)]; c = [0.0] * (n + 1); c[n] = 1.0
    for k in range(1, n + 1):
        M = [[a + c[n - k + 1] * e for a, e in zip(r1, r2)] for r1, r2 in zip(mm(W, M), I)]
        c[n - k] = -sum(mm(W, M)[i][i] for i in range(n)) / k
    return c
def eigvals(W):
    """Roots of the characteristic polynomial by the Durand-Kerner iteration."""
    c = charpoly(W); n = len(W)
    f = lambda z: sum(ck * z ** k for k, ck in enumerate(c))
    z = [(0.4 + 0.9j) ** k for k in range(n)]
    for _ in range(2000):
        z = [zi - f(zi) / math.prod((zi - zj) for j, zj in enumerate(z) if j != i) for i, zi in enumerate(z)]
    return sorted(z, key=lambda v: (-abs(v), v.imag))
def sigma_max(W):
    """Largest singular value by power iteration on W^T W."""
    WT = [list(r) for r in zip(*W)]; A = mm(WT, W); x = [1.0] * len(W)
    for _ in range(5000):
        y = mv(A, x); s = norm(y); x = [v / s for v in y]
    return math.sqrt(norm(mv(A, x)))
for name, W in (("W2", W2), ("W4", W4)):
    ev = eigvals(W)
    print(name, "eigenvalues", ", ".join("%.4f%+.4fi" % (v.real, v.imag) for v in ev),
          "| rho %.4f | sigma_max %.4f" % (max(abs(v) for v in ev), sigma_max(W)))
# 2-dim: start at (1, 1) and at the origin (a fixed point).
xa = [1.0, 1.0]
for _ in range(5000): xa = step(W2, xa)
xb = [0.0, 0.0]
print("W2 from (1,1) after 5000 steps: (%.5f, %.5f) | from the origin: (0, 0)" % tuple(xa))
pre = mv(W2, xa); D = [1 - math.tanh(v) ** 2 for v in pre]
J = [[D[i] * W2[i][j] for j in range(2)] for i in range(2)]
t, d = J[0][0] + J[1][1], J[0][0] * J[1][1] - J[0][1] * J[1][0]
r = cmath.sqrt(t * t - 4 * d)
print("W2 fixed-point residual %.3e | Jacobian eigenvalue moduli there %.3e, %.4f"
      % (norm([u - v for u, v in zip(step(W2, xa), xa)]), *sorted((abs((t - r) / 2), abs((t + r) / 2)))))
print("W2 distance between the two zero-input solutions: %.4f (constant, does not tend to 0)" % norm([u - v for u, v in zip(xa, xb)]))
# 4-dim: five random starts, minimum norm over t in [20000, 22000]; the origin is a fixed point.
random.seed(1); mins = []
for k in range(5):
    x = [random.uniform(-1, 1) for _ in range(4)]
    for _ in range(20000): x = step(W4, x)
    m = 1e9
    for _ in range(2000):
        x = step(W4, x); m = min(m, norm(x))
    mins.append(m)
print("W4 min ||x_t|| over t in [20000, 22000] for 5 random starts:", ", ".join("%.4f" % v for v in mins))
