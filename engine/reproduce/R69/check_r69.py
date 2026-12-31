#!/usr/bin/env python3
"""R69 reproduce script: exact checks (Python standard library only) for the exponential lower bounds
    (A) kappa_V(W_N) >= (N+1)^(N-1) / ((N-1)! sqrt(2N-1)),
    (B) kappa_V(M_N) >= 2 (N+2)^(N-1) / (N+1)!,
where W_N is the Legendre-Galerkin matrix of the integration operator (Vf)(x) = int_{-1}^x f on L2(-1,1)
and M_N is the Legendre dual-Petrov-Galerkin mass matrix of Kong-Shen-Wang-Xiang (Adv. Comput. Math. 50 (2024) 97, eq. (3.6)).

Exact part (fractions.Fraction), for N = 1..NMAX:
  X1  M_N entries (3.6) equal (phi_k, phi*_j) computed by exact integration, and (phi_k', phi*_j) = delta_jk
  X2  det(lam I - G_N) = (-1)^N y_N(-lam) / (2N-1)!!   (G_N: Legendre-coefficient matrix of the truncated V; y_N Bessel polynomial)
  X3  det(lam I - M_N) is proportional to y_N(-lam; 3) (generalised Bessel polynomial, a = 3)
  X4  Krylov exactness: G_N^k e_0 = Legendre coefficients of (1+x)^k/k!, k = 0..N-1
  X5  ||W_N^(N-1) e||^2 = 4^(N-1) / ((N-1)!^2 (2N-1)) for the unit vector e of the constant function
  X6  (M_N^(N-1))_00 = 2^N/(N+1)!
Floating-point part (a consistency check, not part of the proof), N = 1..NFLOAT:
  F1  rho(W_N) <= 2/(N+1) and rho(M_N) <= 2/(N+2) (eigenvalues: Durand-Kerner on the exact characteristic polynomial, Newton polish)
  F2  kappa_2 of the unit-column eigenvector matrix >= the bound in (A) resp. (B)
Prints one line per N and PASS at the end (exit code 0), or FAIL (exit code 1).
"""
import sys
from fractions import Fraction as F
from math import comb, factorial, sqrt

NMAX = 12
NFLOAT = 12

# ---------- exact polynomial helpers (coefficient lists, low -> high) ----------
def padd(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]
def pscale(a, c):
    return [c * x for x in a]
def pmul(a, b):
    out = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out
def pder(a):
    return [i * a[i] for i in range(1, len(a))] or [F(0)]
def pint11(a):  # integral over [-1, 1]
    return sum(F(2, i + 1) * c for i, c in enumerate(a) if i % 2 == 0)

def legendre(n):
    P = [[F(1)], [F(0), F(1)]]
    for k in range(1, n):
        P.append(padd(pscale(pmul([F(0), F(1)], P[k]), F(2 * k + 1, k + 1)), pscale(P[k - 1], F(-k, k + 1))))
    return P[: n + 1]

# ---------- matrices ----------
def G_matrix(N):
    G = [[F(0)] * N for _ in range(N)]
    for k in range(N):
        if k == 0:
            G[0][0] = F(1)
            if N > 1:
                G[1][0] = F(1)
        else:
            if k + 1 < N:
                G[k + 1][k] = F(1, 2 * k + 1)
            G[k - 1][k] = F(-1, 2 * k + 1)
    return G

def M_matrix(N):  # KSWX (3.6)
    M = [[F(0)] * N for _ in range(N)]
    for j in range(N):
        M[j][j] = F(1, 2 * j + 1) - F(1, 2 * j + 3)
        if j >= 1:
            M[j][j - 1] = F(j, (j + 1) * (2 * j + 1))
        if j <= N - 2:
            M[j][j + 1] = -F(j + 2, (j + 1) * (2 * j + 3))
    return M

def charpoly_tridiag(A):
    N = len(A)
    prev, cur = [F(1)], [-A[0][0], F(1)]
    for n in range(1, N):
        p = A[n][n - 1] * A[n - 1][n]
        nxt = [F(0)] * (len(cur) + 1)
        for i, c in enumerate(cur):
            nxt[i + 1] += c
            nxt[i] -= A[n][n] * c
        for i, c in enumerate(prev):
            nxt[i] -= p * c
        prev, cur = cur, nxt
    return cur

def bessel_gen(n, a):  # y_n(z; a) = sum_k C(n,k) (n+a-1)_k (z/2)^k
    out = []
    for k in range(n + 1):
        poch = 1
        for i in range(k):
            poch *= n + a - 1 + i
        out.append(F(comb(n, k) * poch, 2 ** k))
    return out

def neg_arg(p):
    return [c * (-1) ** i for i, c in enumerate(p)]

def proportional(p, q):
    if len(p) != len(q):
        return False
    r = None
    for a, b in zip(p, q):
        if b == 0:
            if a != 0:
                return False
            continue
        if r is None:
            r = a / b
        elif a / b != r:
            return False
    return r is not None

def matvec(A, v):
    return [sum(A[i][j] * v[j] for j in range(len(v))) for i in range(len(A))]

# ---------- floating-point helpers (complex, double precision) ----------
def roots(coeffs_low_high):
    c = [complex(x) for x in coeffs_low_high]
    n = len(c) - 1
    lead = c[-1]
    c = [x / lead for x in c]
    def ev(z):
        s = 0j
        for x in reversed(c):
            s = s * z + x
        return s
    def dev(z):
        s = 0j
        for i in range(n, 0, -1):
            s = s * z + i * c[i]
        return s
    r = [(0.4 + 0.9j) ** k * (0.5 / max(n, 1)) for k in range(n)]
    for _ in range(2000):
        new = []
        for i in range(n):
            den = 1 + 0j
            for j in range(n):
                if j != i:
                    den *= r[i] - r[j]
            new.append(r[i] - ev(r[i]) / den)
        if max(abs(a - b) for a, b in zip(new, r)) < 1e-17:
            r = new
            break
        r = new
    for _ in range(5):
        r = [z - ev(z) / dev(z) if dev(z) != 0 else z for z in r]
    return r

def eigvec_tridiag(A, lam):
    N = len(A)
    x = [1 + 0j] + [0j] * (N - 1)
    for i in range(N - 1):
        s = (complex(A[i][i]) - lam) * x[i]
        if i >= 1:
            s += complex(A[i][i - 1]) * x[i - 1]
        x[i + 1] = -s / complex(A[i][i + 1])
    nrm = sqrt(sum(abs(t) ** 2 for t in x))
    return [t / nrm for t in x]

def inv(Mx):
    n = len(Mx)
    A = [row[:] + [1.0 + 0j if i == j else 0j for j in range(n)] for i, row in enumerate(Mx)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(A[r][col]))
        A[col], A[piv] = A[piv], A[col]
        p = A[col][col]
        A[col] = [t / p for t in A[col]]
        for r in range(n):
            if r != col and A[r][col] != 0:
                f = A[r][col]
                A[r] = [a - f * b for a, b in zip(A[r], A[col])]
    return [row[n:] for row in A]

def lam_max_herm(H, iters=3000):
    n = len(H)
    v = [1.0 + 0j] * n
    lam = 0.0
    for _ in range(iters):
        w = [sum(H[i][j] * v[j] for j in range(n)) for i in range(n)]
        nrm = sqrt(sum(abs(t) ** 2 for t in w))
        v = [t / nrm for t in w]
        lam = nrm
    return lam

def kappa2_unit_columns(A, lams):
    N = len(A)
    cols = [eigvec_tridiag(A, l) for l in lams]
    E = [[cols[j][i] for j in range(N)] for i in range(N)]
    H = [[sum(E[k][i].conjugate() * E[k][j] for k in range(N)) for j in range(N)] for i in range(N)]
    Hi = inv(H)
    return sqrt(lam_max_herm(H) * lam_max_herm(Hi).real)

def main():
    ok_all = True
    P = legendre(NMAX + 2)
    for N in range(1, NMAX + 1):
        G, M = G_matrix(N), M_matrix(N)
        # X1: basis and entries of M_N
        phi = [pscale(padd(P[k], P[k + 1]), F(k + 1)) for k in range(N)]          # times 1/sqrt(2)
        dual = [pscale(padd(P[j], pscale(P[j + 1], F(-1))), F(1, j + 1)) for j in range(N)]  # times 1/sqrt(2)
        x1 = all(pint11(pmul(phi[k], dual[j])) / 2 == M[j][k] and
                 pint11(pmul(pder(phi[k]), dual[j])) / 2 == (1 if j == k else 0)
                 for j in range(N) for k in range(N))
        # X2, X3: characteristic polynomials
        dfac = 1
        for i in range(1, 2 * N, 2):
            dfac *= i
        x2 = charpoly_tridiag(G) == [c * (-1) ** N / dfac for c in neg_arg(bessel_gen(N, 2))]
        x3 = proportional(charpoly_tridiag(M), neg_arg(bessel_gen(N, 3)))
        # X4: Krylov exactness in the Legendre coefficient basis
        v = [F(0)] * N
        v[0] = F(1)
        x4 = True
        for k in range(N):
            target = [F(0)] * N
            for m in range(k + 1):
                target[m] = F((2 * m + 1) * 2 ** k * factorial(k) ** 2, factorial(k - m) * factorial(k + m + 1)) / factorial(k)
            if v != target:
                x4 = False
            v = matvec(G, v)
        # X5: ||W^(N-1) e||^2, e = coordinates of 1/sqrt(2); Legendre coefficient a_m has orthonormal coordinate a_m sqrt(2/(2m+1))
        u = [F(0)] * N
        u[0] = F(1)
        for _ in range(N - 1):
            u = matvec(G, u)
        norm2 = sum(u[m] ** 2 * F(2, 2 * m + 1) for m in range(N)) / 2
        x5 = norm2 == F(4 ** (N - 1), factorial(N - 1) ** 2 * (2 * N - 1))
        # X6
        w = [F(0)] * N
        w[0] = F(1)
        for _ in range(N - 1):
            w = matvec(M, w)
        x6 = w[0] == F(2 ** N, factorial(N + 1))
        line = f"N={N:2d} exact: X1={x1} X2={x2} X3={x3} X4={x4} X5={x5} X6={x6}"
        ok = x1 and x2 and x3 and x4 and x5 and x6
        if N <= NFLOAT:
            lw = roots(neg_arg(bessel_gen(N, 2))) if N > 1 else [1 + 0j]
            lm = roots(charpoly_tridiag(M)) if N > 1 else [complex(M[0][0])]
            rw, rm = max(abs(z) for z in lw), max(abs(z) for z in lm)
            f1 = rw <= 2 / (N + 1) * (1 + 1e-9) and rm <= 2 / (N + 2) * (1 + 1e-9)
            # W_N = S^-1 G S with S = diag(sqrt((2k+1)/2)); eigenvectors of W_N: S^-1 times those of G
            s = [sqrt((2 * k + 1) / 2) for k in range(N)]
            Wf = [[float(G[i][j]) * s[j] / s[i] for j in range(N)] for i in range(N)]
            Mf = [[float(M[i][j]) for j in range(N)] for i in range(N)]
            if N == 1:
                kw = km = 1.0
            else:
                kw = kappa2_unit_columns(Wf, lw)
                km = kappa2_unit_columns(Mf, lm)
            bA = (N + 1) ** (N - 1) / (factorial(N - 1) * sqrt(2 * N - 1))
            bB = 2 * (N + 2) ** (N - 1) / factorial(N + 1)
            f2 = kw >= bA and km >= bB
            line += (f" | float: rho(W)(N+1)/2={rw*(N+1)/2:.6f} rho(M)(N+2)/2={rm*(N+2)/2:.6f}"
                     f" kappa2(E_W)={kw:.4e}>=boundA={bA:.4e} kappa2(E_M)={km:.4e}>=boundB={bB:.4e} F1={f1} F2={f2}")
            ok = ok and f1 and f2
        print(line)
        ok_all = ok_all and ok
    print("PASS" if ok_all else "FAIL")
    sys.exit(0 if ok_all else 1)

if __name__ == "__main__":
    main()
