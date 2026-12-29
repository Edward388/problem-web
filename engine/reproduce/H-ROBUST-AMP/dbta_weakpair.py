#!/usr/bin/env python3
"""Code C (r70 dBTA, 2026-12-29): exact weak-selection derivative rho'(lambda) = d rho/dr at r = 1 for the lambda-mixed Bd/dB
Moran process on ANY connected weighted graph (no self-loops), uniform initialisation, by the reproductive-value / pair-sum
method (Allen et al. 2017 SI Sec. B; Allen et al. 2020 App. B), extended here to the mixture (one-agent derivation, validated
exactly against the full-chain codes A3 and B; see DBTA.md). Neutral replacement probabilities q_uv (v replaced by u's offspring):
  q_uv = lam (1/N) w_uv / w_u + (1 - lam) (1/N) w_uv / w_v.
pi: sum_v q_uv pi_v = pi_u sum_w q_wu, sum pi = 1 (x-hat = sum pi_v x_v is a neutral martingale).
Phi_ab = sum_t E0[x_a(1 - x_b)] solves sum_u q_ua (Phi_ab - Phi_ub) + sum_u q_ub (Phi_ab - Phi_au) = 1/N (a != b), Phi_aa = 0.
rho' = sum_t E0[Delta'(x_t)], Delta' = (1/N) sum_{u,v} pi_v [lam (w_uv/w_u) ((x_u-x_v)x_u - (x_u-x_v)M/N)
                                                     + (1-lam)(w_uv/w_v) ((x_u-x_v)x_u - (x_u-x_v)m_v)],  m_v = sum_k p_vk x_k."""
from fractions import Fraction as Fr

def gauss(M, b):
    n = len(M); A = [row[:] + [b[i]] for i, row in enumerate(M)]
    for c in range(n):
        p = next(i for i in range(c, n) if A[i][c] != 0); A[c], A[p] = A[p], A[c]
        pv = A[c][c]; rc = [x / pv for x in A[c]]; A[c] = rc
        nz = [j for j in range(c, n + 1) if rc[j] != 0]
        for i in range(n):
            if i != c and A[i][c] != 0:
                f = A[i][c]; Ai = A[i]
                for j in nz: Ai[j] -= f * rc[j]
    return [A[i][n] for i in range(n)]

def rho_prime(W, lam):
    N = len(W); lam = Fr(lam)
    w = [[Fr(W[u].get(v, 0)) for v in range(N)] for u in range(N)]
    wd = [sum(w[u]) for u in range(N)]
    q = [[(lam * w[u][v] / wd[u] + (1 - lam) * w[u][v] / wd[v]) / N for v in range(N)] for u in range(N)]
    # pi
    M = [[Fr(0)] * N for _ in range(N)]
    for u in range(N):
        for v in range(N): M[u][v] += q[u][v]
        M[u][u] -= sum(q[x][u] for x in range(N))
    M[N - 1] = [Fr(1)] * N; rhs = [Fr(0)] * (N - 1) + [Fr(1)]
    pi = gauss(M, rhs)
    # Phi on ordered pairs a != b
    pairs = [(a, b) for a in range(N) for b in range(N) if a != b]; idx = {p: k for k, p in enumerate(pairs)}
    K = len(pairs); A = [[Fr(0)] * K for _ in range(K)]
    for (a, b), k in idx.items():
        for u in range(N):
            if q[u][a]:
                A[k][k] += q[u][a]
                if u != b: A[k][idx[(u, b)]] -= q[u][a]
            if q[u][b]:
                A[k][k] += q[u][b]
                if a != u: A[k][idx[(a, u)]] -= q[u][b]
    ph = gauss(A, [Fr(1, N)] * K)
    Y = lambda a, b: Fr(0) if a == b else ph[idx[(a, b)]]
    p = [[w[v][k] / wd[v] for k in range(N)] for v in range(N)]
    tot = Fr(0)
    for u in range(N):
        for v in range(N):
            if not w[u][v]: continue
            yuv, yvu = Y(u, v), Y(v, u)
            xM = N * (yuv - yvu) + sum(Y(v, k) - Y(u, k) for k in range(N))
            xm = (yuv - yvu) + sum(p[v][k] * (Y(v, k) - Y(u, k)) for k in range(N) if p[v][k])
            tot += pi[v] * (lam * w[u][v] / wd[u] * (yuv - xM / N) + (1 - lam) * w[u][v] / wd[v] * (yuv - xm))
    return tot / N
