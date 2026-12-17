#!/usr/bin/env python3
"""N-FLUID-2a elementary check: along the Euler-Zeitlin flow, is F(W) = |odd-l part of W|^2 conserved?
For N = 4 (su(2) < sp(2) < su(4), odd l = sp(2), even l = complement of a symmetric pair) H is a combination of
|W_1|^2, |W_odd|^2 and the Casimir tr W^2, hence F is a first integral commuting with |L|^2, L_z: Liouville
integrable.  For N >= 5 F is not conserved (check printed).  usage: zeit_check.py N T seed"""
import sys, numpy as np
from scipy.integrate import solve_ivp
N = int(sys.argv[1]); T = float(sys.argv[2]); rng = np.random.default_rng(int(sys.argv[3]))
j = (N - 1) / 2; ms = np.arange(j, -j - 1, -1)
Jz = np.diag(ms).astype(complex); Jp = np.zeros((N, N), complex)
for k in range(1, N): Jp[k - 1, k] = np.sqrt(j * (j + 1) - ms[k] * (ms[k] + 1))
J = [(Jp + Jp.conj().T) / 2, (Jp - Jp.conj().T) / 2j, Jz]
def lap(W): return -sum(Ja @ (Ja @ W - W @ Ja) - (Ja @ W - W @ Ja) @ Ja for Ja in J)
E = np.eye(N * N); L = np.array([lap(E[:, i].reshape(N, N)).ravel() for i in range(N * N)]).T
ev, V = np.linalg.eig(L); Vi = np.linalg.inv(V)
ell = np.rint((-1 + np.sqrt(1 + 4 * np.maximum(-ev.real, 0))) / 2).astype(int)
def proj(W, sel):
    c = Vi @ W.ravel(); c[~sel] = 0; return (V @ c).reshape(N, N)
def invlap(W):
    c = Vi @ W.ravel(); g = ell > 0; c[~g] = 0; c[g] /= ev[g]; return (V @ c).reshape(N, N)
def rhs(t, y):
    W = (y[:N*N] + 1j * y[N*N:]).reshape(N, N); P = invlap(W); D = P @ W - W @ P
    return np.concatenate([D.real.ravel(), D.imag.ravel()])
A = rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N)); A = A - A.conj().T; A -= np.trace(A) / N * np.eye(N); A /= np.linalg.norm(A)
y0 = np.concatenate([A.real.ravel(), A.imag.ravel()])
sol = solve_ivp(rhs, (0, T), y0, method='DOP853', rtol=1e-12, atol=1e-14, dense_output=True)
odd = (ell % 2 == 1); l1 = (ell == 1)
for t in np.linspace(0, T, 6):
    y = sol.sol(t); W = (y[:N*N] + 1j * y[N*N:]).reshape(N, N)
    print('N %d t %7.1f |W_odd|^2 %.12f |W_1|^2 %.12f' % (N, t, np.linalg.norm(proj(W, odd))**2, np.linalg.norm(proj(W, l1))**2))
