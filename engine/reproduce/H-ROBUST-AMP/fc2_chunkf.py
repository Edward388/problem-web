#!/usr/bin/env python3
"""Code F (FC-2): float, vectorised, scipy-sparse solver for an embedded chunk "h hubs + n K_2 blades" (Allen et al. 2020 family;
Fan = h 1, not clique), lambda-mixed Bd/dB; background of nbg vertices with fixed fitness fbg (the other homogeneous chunk).
Written independently of fc2_core.transitions_bg / dbta_lumped (transitions re-derived; see comments 1-8).
State (k, c1, c2): k mutant hubs, c_j blades with j mutants (c0 = n - c1 - c2).
Returns (phi_uniform, pi_hub, pi_blade, q_hub, q_blade) as in fc2_core.chunk_exact."""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spl

def chunk_float(h, n, clique, eps, r, lam, nbg=0, fbg=1.0, m=2):
    assert m == 2
    r = float(r); lam = float(lam); eps = float(eps); fbg = float(fbg)
    hh = 1.0 if clique else 0.0
    Nc = h + 2 * n; Nt = Nc + nbg
    S2 = (n + 1) * (n + 2) // 2
    c2s, c1s = [], []
    for c2 in range(n + 1):
        for c1 in range(n - c2 + 1): c2s.append(c2); c1s.append(c1)
    c1a = np.array(c1s); c2a = np.array(c2s)
    K = np.repeat(np.arange(h + 1), S2); C1 = np.tile(c1a, h + 1); C2 = np.tile(c2a, h + 1)
    C0 = n - C1 - C2
    ns = len(K)
    def idx(k, c1, c2): return k * S2 + c2 * (2 * n + 3 - c2) // 2 + c1
    wH = hh * (h - 1) + 2 * n * eps; wB = 1.0 + h * eps
    Mb = C1 + 2 * C2; Rb = 2 * n - Mb; M = K + Mb
    F = r * M + (Nc - M) + nbg * fbg
    one = 1.0 - lam
    rows, cols, vals = [], [], []
    def T(p, k2, c12, c22):
        p = np.asarray(p, dtype=float) * np.ones(ns)
        mask = p > 0
        rows.append(np.nonzero(mask)[0]); cols.append(idx(k2[mask], c12[mask], c22[mask])); vals.append(p[mask])
    Kh = h - K
    # Bd 1: mutant hub -> resident hub (clique); -> resident vertex of 0-blade / 1-blade
    T(lam * r * K / F * hh * Kh / wH, K + 1, C1, C2)
    T(lam * r * K / F * eps * 2 * C0 / wH, K, C1 + 1, C2)
    T(lam * r * K / F * eps * C1 / wH, K, C1 - 1, C2 + 1)
    # Bd 2: resident hub -> mutant hub; -> mutant vertex of 1-blade / 2-blade
    T(lam * Kh / F * hh * K / wH, K - 1, C1, C2)
    T(lam * Kh / F * eps * C1 / wH, K, C1 - 1, C2)
    T(lam * Kh / F * eps * 2 * C2 / wH, K, C1 + 1, C2 - 1)
    # Bd 3: mutant blade vertex (1-blade: C1, 2-blade: 2 C2) -> resident partner (1-blade only) / resident hub
    T(lam * r * C1 / F * 1.0 / wB, K, C1 - 1, C2 + 1)
    T(lam * r * (C1 + 2 * C2) / F * eps * Kh / wB, K + 1, C1, C2)
    # Bd 4: resident blade vertex (0-blade: 2 C0, 1-blade: C1) -> mutant partner (1-blade) / mutant hub
    T(lam * C1 / F * 1.0 / wB, K, C1 - 1, C2)
    T(lam * (2 * C0 + C1) / F * eps * K / wB, K - 1, C1, C2)
    # dB 5: resident hub dies
    mut = r * (hh * K + eps * Mb); res = hh * (Kh - 1) + eps * Rb
    with np.errstate(divide='ignore', invalid='ignore'):
        T(np.where(Kh > 0, one * Kh / Nt * mut / (mut + res), 0), K + 1, C1, C2)
        # dB 6: mutant hub dies
        mut = r * (hh * (K - 1) + eps * Mb); res = hh * Kh + eps * Rb
        T(np.where(K > 0, one * K / Nt * res / (mut + res), 0), K - 1, C1, C2)
        # dB 7: resident vertex of 0-blade dies / of 1-blade dies
        mut = r * eps * K; res = 1.0 + eps * Kh
        T(np.where(C0 > 0, one * 2 * C0 / Nt * mut / (mut + res), 0), K, C1 + 1, C2)
        mut = r * (1.0 + eps * K); res = eps * Kh
        T(np.where(C1 > 0, one * C1 / Nt * mut / (mut + res), 0), K, C1 - 1, C2 + 1)
        # dB 8: mutant vertex of 1-blade dies / of 2-blade dies
        mut = r * eps * K; res = 1.0 + eps * Kh
        T(np.where(C1 > 0, one * C1 / Nt * res / (mut + res), 0), K, C1 - 1, C2)
        mut = r * (1.0 + eps * K); res = eps * Kh
        T(np.where(C2 > 0, one * 2 * C2 / Nt * res / (mut + res), 0), K, C1 + 1, C2 - 1)
    R = np.concatenate(rows); Cc = np.concatenate(cols); V = np.concatenate(vals)
    full = idx(h, 0, n); zero = idx(0, 0, 0)
    keep = (R != full) & (R != zero)
    R, Cc, V = R[keep], Cc[keep], V[keep]
    out = np.bincount(R, weights=V, minlength=ns)
    A = sp.coo_matrix((-V, (R, Cc)), shape=(ns, ns)).tocsr() + sp.diags(out)
    A = A.tolil(); A[full, full] = 1.0; A[zero, zero] = 1.0; A = A.tocsc()
    b = np.zeros(ns); b[full] = 1.0
    x = spl.spsolve(A, b)
    resid = np.max(np.abs(A @ x - b))
    hub1 = x[idx(1, 0, 0)]; bl1 = x[idx(0, 1, 0)]
    hubq = x[idx(h - 1, 0, n)]; blq = x[idx(h, 1, n - 1)]
    phi = (h * hub1 + 2 * n * bl1) / Nc
    return phi, hub1, bl1, hubq, blq, resid
