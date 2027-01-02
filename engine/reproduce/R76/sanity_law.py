"""R76 sanity script (NOT evidence, NOT part of the proof).

Discrete analogue of the ground-state bound (c) of R76 for d = 1, m = 2: on a ring of n points with spacing h,
P = (D2)^2 + diag(V) with D2 the periodic second-difference matrix. w is the row sum of |P^{-1}| (times h), the discrete
absolute landscape. The script prints lambda_1 * max w for random and stiff potentials. The lower bound 1 <= lambda_1 max w
holds exactly for every symmetric positive definite matrix (Schur test); the upper values only illustrate that the
product stays bounded. Needs Python 3 with numpy.
"""
import numpy as np

rng = np.random.default_rng(1)


def product(n, h, V):
    I = np.eye(n)
    L = (np.roll(I, 1, 0) + np.roll(I, -1, 0) - 2 * I) / h**2
    A = L @ L + np.diag(V)
    G = np.linalg.inv(A) / h
    w = np.abs(G).sum(1) * h
    lam = np.linalg.eigvalsh(A)[0]
    return lam * w.max()


names = {0: "Bernoulli 0/1e2, p = 1/2", 1: "Bernoulli 0/1e4, p = 1/10", 2: "point supports 1e6, random spacing"}
res = []
for n in (64, 128, 256):
    for t in range(12):
        h = 0.25
        kind = t % 3
        if kind == 0:
            V = rng.choice([0, 1e2], n, p=[0.5, 0.5])
        elif kind == 1:
            V = rng.choice([0, 1e4], n, p=[0.9, 0.1])
        else:
            V = np.zeros(n)
            V[:: int(rng.integers(3, 12))] = 1e6
        res.append((n, kind, product(n, h, V)))
T = [r[2] for r in res]
print("potentials tried:", len(res), "(n in 64, 128, 256; spacing h = 1/4)")
for k in range(3):
    vals = [r[2] for r in res if r[1] == k]
    print("  %-36s lambda_1*max w in [%.3f, %.3f]" % (names[k], min(vals), max(vals)))
print("overall min %.3f  max %.3f" % (min(T), max(T)))
ok = all(x >= 1 - 1e-9 for x in T)
print("lower bound lambda_1*max w >= 1 holds in every case:", ok)
print("SANITY RUN DONE" if ok else "SANITY RUN FAILED")
