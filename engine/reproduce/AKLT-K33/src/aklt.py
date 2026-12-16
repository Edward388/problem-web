#!/usr/bin/env python3
"""AKLT Hamiltonian on a finite simple graph: exact spectral gap and spin of the first excitation.

Model (route N, question Q1a/Q1b, round 3): vertex v carries spin s_v = deg(v)/2;
H_G = sum over edges uv of the projector onto total spin s_u + s_v of the pair.
The VBS state is a zero-energy singlet ground state.

For each graph (graph6 on stdin, one per line) we compute, in the sectors Sz = M (M = 0, 1, 2, ...),
the lowest eigenvalues, and output one JSON line:
  n, m, degs, g6, E0 (lowest, should be 0), gs_deg (multiplicity of 0 in Sz=0),
  gap (lowest positive eigenvalue), spins_at_gap (dict S -> number of spin-S multiplets at the gap level),
  E1_by_S (lowest energy among states of total spin >= M, i.e. lowest in sector M, for M = 0 (excited), 1, 2, ...),
  method (dense / lanczos), dim0.
Multiplets at the gap level: n_M = number of eigenvalues equal to the gap (tol) in sector Sz = M;
number of spin-S multiplets = n_S - n_{S+1}.
"""
import sys, json, math, argparse
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla


def g6_decode(s):
    s = s.strip()
    data = [ord(c) - 63 for c in s]
    n = data[0]
    bits = []
    for x in data[1:]:
        for k in range(5, -1, -1):
            bits.append((x >> k) & 1)
    edges = []
    t = 0
    for j in range(1, n):
        for i in range(j):
            if bits[t]:
                edges.append((i, j))
            t += 1
    return n, edges


def spin_ops(d):
    """Spin s = (d-1)/2 matrices in basis a = 0..d-1, m = a - s (Sz increasing with a)."""
    s = (d - 1) / 2.0
    m = np.arange(d) - s
    Sz = np.diag(m)
    Sp = np.zeros((d, d))
    for a in range(d - 1):  # S+ |m> = sqrt(s(s+1) - m(m+1)) |m+1>
        Sp[a + 1, a] = math.sqrt(s * (s + 1) - m[a] * (m[a] + 1))
    return Sz, Sp, Sp.T.copy(), s


_PCACHE = {}


def pair_projector(du, dv):
    """Projector onto total spin s_u + s_v for local dims du, dv; returns dense (du*dv)^2 matrix
    indexed by a*dv + b."""
    key = (du, dv)
    if key in _PCACHE:
        return _PCACHE[key]
    Szu, Spu, Smu, su = spin_ops(du)
    Szv, Spv, Smv, sv = spin_ops(dv)
    SS = np.kron(Szu, Szv) + 0.5 * (np.kron(Spu, Smv) + np.kron(Smu, Spv))
    Jmax = su + sv
    I = np.eye(du * dv)
    P = I.copy()
    cmax = (Jmax * (Jmax + 1) - su * (su + 1) - sv * (sv + 1)) / 2
    J = abs(su - sv)
    while J < Jmax - 1e-9:
        c = (J * (J + 1) - su * (su + 1) - sv * (sv + 1)) / 2
        P = P @ (SS - c * I) / (cmax - c)
        J += 1
    P[np.abs(P) < 1e-14] = 0.0
    _PCACHE[key] = P
    return P


def sector_codes(dims, K):
    """All mixed-radix codes (digit v in 0..dims[v]-1, weight w_v = prod_{u<v} dims[u]) with digit sum K, sorted."""
    n = len(dims)
    w = np.ones(n, dtype=np.int64)
    for v in range(1, n):
        w[v] = w[v - 1] * dims[v - 1]
    rem_max = np.zeros(n + 1, dtype=np.int64)
    for v in range(n - 1, -1, -1):
        rem_max[v] = rem_max[v + 1] + dims[v] - 1
    codes = np.zeros(1, dtype=np.int64)
    sums = np.zeros(1, dtype=np.int64)
    for v in range(n):
        cs, ss = [], []
        for a in range(dims[v]):
            ns = sums + a
            ok = (ns <= K) & (ns + rem_max[v + 1] >= K)
            cs.append(codes[ok] + a * w[v])
            ss.append(ns[ok])
        codes = np.concatenate(cs)
        sums = np.concatenate(ss)
    codes.sort()
    return codes, w


def build_H(dims, edges, K):
    codes, w = sector_codes(dims, K)
    D = len(codes)
    rows, cols, vals = [], [], []
    for (u, v) in edges:
        du, dv = dims[u], dims[v]
        P = pair_projector(du, dv)
        au = (codes // w[u]) % du
        av = (codes // w[v]) % dv
        for a in range(du):
            for b in range(dv):
                sel = np.nonzero((au == a) & (av == b))[0]
                if sel.size == 0:
                    continue
                for a2 in range(du):
                    b2 = a + b - a2
                    if b2 < 0 or b2 >= dv:
                        continue
                    val = P[a2 * dv + b2, a * dv + b]
                    if val == 0.0:
                        continue
                    if a2 == a:
                        rows.append(sel); cols.append(sel); vals.append(np.full(sel.size, val))
                    else:
                        newc = codes[sel] + (a2 - a) * w[u] + (b2 - b) * w[v]
                        idx = np.searchsorted(codes, newc)
                        rows.append(idx); cols.append(sel); vals.append(np.full(sel.size, val))
    if D == 0:
        return None, 0
    r = np.concatenate(rows); c = np.concatenate(cols); x = np.concatenate(vals)
    H = sp.csr_matrix((x, (r, c)), shape=(D, D))
    H.sum_duplicates()
    return H, D


def lowest(H, D, k, dense_max):
    if D == 0:
        return np.array([]), "empty"
    if D <= dense_max:
        ev = np.linalg.eigvalsh(H.toarray())
        return ev[:k], "dense"
    kk = min(k, D - 2)
    ev = sla.eigsh(H, k=kk, which="SA", tol=1e-11, maxiter=200000, return_eigenvectors=False)
    return np.sort(ev), "lanczos"


def analyse(n, edges, k=8, dense_max=3000, tol=1e-7):
    deg = [0] * n
    for u, v in edges:
        deg[u] += 1; deg[v] += 1
    dims = [d + 1 for d in deg]
    E = len(edges)  # Sz = sum(a) - E
    out = {"n": n, "m": E, "degs": sorted(deg, reverse=True)}
    H0, D0 = build_H(dims, edges, E)
    ev0, meth = lowest(H0, D0, k, dense_max)
    out["dim0"] = D0; out["method"] = meth
    out["E0"] = float(ev0[0])
    gs_deg = int(np.sum(np.abs(ev0) < tol))
    out["gs_deg"] = gs_deg
    pos = ev0[ev0 > tol]
    if pos.size == 0:
        out["gap"] = None
        return out
    gap = float(pos[0])
    out["gap"] = gap
    counts = {0: int(np.sum(np.abs(ev0 - gap) < tol * max(1, gap)))}
    lowest_by_M = {0: gap}
    saturated = counts[0] >= len(ev0) - gs_deg and meth == "lanczos"
    M = 1
    Smax = sum(deg) // 2  # = E (total spin max = sum s_v = E)
    while M <= Smax:
        HM, DM = build_H(dims, edges, E + M)
        evM, _ = lowest(HM, DM, k, dense_max)
        if evM.size == 0:
            counts[M] = 0
            break
        lowest_by_M[M] = float(evM[0])
        cM = int(np.sum(np.abs(evM - gap) < tol * max(1, gap)))
        if meth == "lanczos" and cM >= len(evM):
            saturated = True
        counts[M] = cM
        if cM == 0:
            break
        M += 1
    spins = {}
    for S in sorted(counts):
        nxt = counts.get(S + 1, 0)
        if counts[S] - nxt > 0:
            spins[S] = counts[S] - nxt
    out["spins_at_gap"] = spins
    out["lowest_by_M"] = lowest_by_M
    out["deg_saturated"] = bool(saturated)
    out["S1_in_first"] = 1 in spins
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--k", type=int, default=8)
    ap.add_argument("--dense-max", type=int, default=3000)
    ap.add_argument("--maxdim", type=int, default=10**9, help="skip graphs whose Sz=0 dim estimate exceeds this")
    a = ap.parse_args()
    for line in sys.stdin:
        line = line.strip()
        if not line or line.startswith(">"):
            continue
        n, edges = g6_decode(line)
        if not edges:
            continue
        r = analyse(n, edges, k=a.k, dense_max=a.dense_max)
        r["g6"] = line
        print(json.dumps(r), flush=True)


if __name__ == "__main__":
    main()
