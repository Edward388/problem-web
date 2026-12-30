# Reproduce: secrecy gain of Construction A4 lattices of two length-10 formally self-dual Z4 codes
# (arXiv 2303.08083v3: Example 30 gives 1.379 for the Gulliver-Harada length-10 code; Table I row
# "[10, 2^10, 6] [27, p. 127]" gives 1.478; Table II gives 1.478 to "[10, 2^10, 4, 8] [37, p. 229]").
# Definition used (paper, Def. 27 and Thm 28): Lambda = (1/2)(C + 4Z^n), vol 1 since |C| = 2^n;
# Xi(tau) = Theta_{Z^n}(i tau) / Theta_Lambda(i tau); secrecy gain xi = sup_{tau>0} Xi(tau).
# Method A: swe -> Jacobi theta functions (Theorem 28 identity), evaluated with mpmath.jtheta at q = e^{-pi tau}.
# Method B: direct theta summation over the lattice, coset by coset, no swe and no theta identity.
# Run: python3 le14_reproduce.py   (about 5 s)
import itertools
import mpmath as mp
mp.mp.dps = 40
n = 10
def code_from_circulant(r):
    A = [[r[(j - i) % 5] for j in range(5)] for i in range(5)]
    G = [[1 if l == i else 0 for l in range(5)] + A[i] for i in range(5)]
    C = set()
    for u in itertools.product(range(4), repeat=5):
        C.add(tuple(sum(u[i] * G[i][j] for i in range(5)) % 4 for j in range(n)))
    D = set()
    H = [[(-A[j][i]) % 4 for j in range(5)] + [1 if l == i else 0 for l in range(5)] for i in range(5)]
    for u in itertools.product(range(4), repeat=5):
        D.add(tuple(sum(u[i] * H[i][j] for i in range(5)) % 4 for j in range(n)))
    return sorted(C), sorted(D)
def swe(C):
    d = {}
    for c in C:
        k = (c.count(0), sum(1 for x in c if x in (1, 3)), c.count(2)); d[k] = d.get(k, 0) + 1
    return d
def dlee(C): return min(sum(min(x, 4 - x) for x in c) for c in C if any(c))
def deuc(C): return min(sum(min(x, 4 - x) ** 2 for x in c) for c in C if any(c))
def xi_A(S, tau):
    q = mp.exp(-mp.pi * tau)
    t3, t4 = mp.jtheta(3, 0, q), mp.jtheta(4, 0, q)
    a, b, c = t3 + t4, mp.root(t3**4 - t4**4, 4), t3 - t4
    return 2**n * t3**n / mp.fsum(m * a**i * b**j * c**k for (i, j, k), m in S.items())
def xi_B(C, tau, N=25):
    th = [mp.fsum(mp.exp(-mp.pi * tau * (a + 4 * k)**2 / 4) for k in range(-N, N + 1)) for a in range(4)]
    tl = mp.fsum(mp.fprod(th[x] for x in c) for c in C)
    z = mp.fsum(mp.exp(-mp.pi * tau * k * k) for k in range(-N, N + 1))
    return z**n / tl
# Table II swe of [37, p. 229] as printed (a^i b^j c^k -> (i, j, k): coefficient)
T37 = {(10,0,0):1,(8,0,2):5,(6,2,2):40,(6,0,4):10,(5,4,1):40,(4,2,4):80,(4,0,6):10,(3,6,1):160,(3,4,3):240,
       (2,8,0):80,(2,2,6):40,(2,0,8):5,(1,6,3):160,(1,4,5):40,(0,10,0):32,(0,8,2):80,(0,0,10):1}
codes = {'C10_dLee6 (circulant row 0,1,1,1,2)': (0, 1, 1, 1, 2), 'C10_dLee4 (circulant row 0,0,1,2,2)': (0, 0, 1, 2, 2)}
for name, r in codes.items():
    C, D = code_from_circulant(r)
    S = swe(C)
    print(name, '| |C| =', len(C), '| formally self-dual:', swe(D) == S, '| dLee =', dlee(C), '| dE =', deuc(C),
          '| swe equals Table II [37, p.229]:', S == T37)
    A1, B1 = xi_A(S, 1), xi_B(C, 1)
    print('   Xi(1) method A =', mp.nstr(A1, 20), ' method B =', mp.nstr(B1, 20), ' |A-B| =', mp.nstr(abs(A1 - B1), 3))
    taus = [mp.mpf(10)**(mp.mpf(k) / 100) for k in range(-100, 101)]
    vals = [xi_A(S, tt) for tt in taus]
    j = max(range(len(vals)), key=lambda i: vals[i])
    print('   max of Xi on log grid tau in [0.1, 10] (201 points): tau =', mp.nstr(taus[j], 6), ' Xi =', mp.nstr(vals[j], 12),
          '| Xi(0.5) =', mp.nstr(xi_B(C, mp.mpf('0.5')), 12), ' Xi(2) =', mp.nstr(xi_B(C, 2), 12))
