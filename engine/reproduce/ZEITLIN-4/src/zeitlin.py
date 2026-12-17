#!/usr/bin/env python3
"""N-FLUID-2a: Euler-Zeitlin on S^2, W in su(N), dW/dt = [P, W], Delta_N P = W, Delta_N W = -sum_a [J_a,[J_a,W]]
(Hoppe-Yau Laplacian = minus the adjoint Casimir of the spin-(N-1)/2 representation; eigenvalue -l(l+1) on the
spin-l part, l = 1..N-1).  Largest Lyapunov exponent by Benettin's two-trajectory method (DOP853, rtol 1e-11),
at two horizons and two separations; prints conserved-quantity drift as a check.
usage: zeitlin.py N T seed
"""
import sys, numpy as np
from scipy.integrate import solve_ivp
N = int(sys.argv[1]); T = float(sys.argv[2]); rng = np.random.default_rng(int(sys.argv[3]))
j = (N - 1) / 2; ms = np.arange(j, -j - 1, -1)
Jz = np.diag(ms).astype(complex)
Jp = np.zeros((N, N), complex)
for k in range(1, N): Jp[k - 1, k] = np.sqrt(j * (j + 1) - ms[k] * (ms[k] + 1))
Jx = (Jp + Jp.conj().T) / 2; Jy = (Jp - Jp.conj().T) / 2j
J = [Jx, Jy, Jz]
# Delta_N as a real symmetric matrix on R^{2N^2} (real and imaginary parts; -sum ad_J^2 is self-adjoint for the
# Euclidean product Re tr(X^* Y)), diagonalised by eigh (orthogonal eigenvectors: well conditioned for every N)
def lap(W): return -sum(Ja @ (Ja @ W - W @ Ja) - (Ja @ W - W @ Ja) @ Ja for Ja in J)
def c2r(W): return np.concatenate([W.real.ravel(), W.imag.ravel()])
def r2c(v): return (v[:N*N] + 1j * v[N*N:]).reshape(N, N)
E = np.eye(2 * N * N)
L = np.array([c2r(lap(r2c(E[:, i]))) for i in range(2 * N * N)]).T
L = (L + L.T) / 2
ev, V = np.linalg.eigh(L)
def invlap(W):
    c = V.T @ c2r(W); good = np.abs(ev) > 1e-9; c[~good] = 0; c[good] /= ev[good]
    return r2c(V @ c)
def rhs(t, y):
    W = (y[:N*N] + 1j * y[N*N:]).reshape(N, N); P = invlap(W); D = P @ W - W @ P
    return np.concatenate([D.real.ravel(), D.imag.ravel()])
def rand_su():
    A = rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N)); A = A - A.conj().T; A -= np.trace(A) / N * np.eye(N)
    return A / np.linalg.norm(A)
def pack(W): return np.concatenate([W.real.ravel(), W.imag.ravel()])
def unpack(y): return (y[:N*N] + 1j * y[N*N:]).reshape(N, N)
# 2026-12-17 (coordinator): round-off leaves su(N) and the flow on gl(N) is unstable off su(N) (norm grows from t ~ 2000
# at N = 5, then blows up); project back onto skew-Hermitian traceless matrices after every unit step.
def proj(y):
    W = unpack(y); W = (W - W.conj().T) / 2; W -= np.trace(W) / N * np.eye(N); return pack(W)
def ham(W): return float(np.real(np.trace(invlap(W) @ W.conj().T)))
W0 = rand_su(); y = pack(W0)
for d0 in (1e-8, 1e-9):
    dW = rand_su(); z = pack(W0 + d0 * dW); yy = y.copy(); s = 0.0; tau = 1.0; t = 0.0; rec = []
    while t < T - 1e-9:
        a = proj(solve_ivp(rhs, (0, tau), yy, method='DOP853', rtol=1e-11, atol=1e-13).y[:, -1])
        b = proj(solve_ivp(rhs, (0, tau), z, method='DOP853', rtol=1e-11, atol=1e-13).y[:, -1])
        d = np.linalg.norm(b - a); s += np.log(d / d0); t += tau
        z = a + (b - a) * d0 / d; yy = a
        if abs(t - T / 4) < 1e-9 or abs(t - T / 2) < 1e-9 or abs(t - T) < 1e-9: rec.append((t, s / t))
    Wf = unpack(yy)
    drift = (abs(ham(Wf) - ham(W0)), np.linalg.norm(np.sort(np.linalg.eigvals(1j * Wf).real) - np.sort(np.linalg.eigvals(1j * W0).real)))
    print('N', N, 'd0', d0, 'lyap(t)', ' '.join('%g:%.5f' % r for r in rec), 'drift H %.1e spec %.1e' % drift)
