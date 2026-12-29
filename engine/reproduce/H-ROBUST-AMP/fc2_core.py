#!/usr/bin/env python3
"""FC-2 (r70 H-ROBUST-AMP, 2026-12-29): Svoboda et al. 2024 A_N template under lambda-mixed Bd/dB updating.
Chunks are "hub group + n identical K_m blades" graphs (Allen et al. 2020 family): h hubs (clique of weight 1 if clique), n blades K_m
(weight 1 inside), every hub joined to every blade vertex with weight eps. A^Bd chunk scaled by 1/t, A^dB chunk unscaled, one connector
edge of weight 1/t^3 between u (hub or blade vertex of A^Bd) and v (hub or blade vertex of A^dB) (Svoboda Fig. 4a scaling).
This file: (1) exact chunk quantities (phi uniform, pi from a hub, pi from a blade vertex) via dbta_lumped.transitions (Code A3) and an
own Fraction solve; (2) the separated-limit formula rho_inf (t -> infinity); (3) the explicit whole graph for Code B.
lambda = probability of a Bd step; uniform initialisation; reference K_N without self-loops."""
import sys, os
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import dbta_lumped as A3
import bridge_lumped as A2

def _gauss(A, nn):
    for col in range(nn):
        piv = next(i for i in range(col, nn) if A[i][col] != 0)
        if piv != col: A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]; rc = A[col]
        nz = [j for j in range(col + 1, nn + 1) if rc[j] != 0]
        for i in range(col + 1, nn):
            if A[i][col] != 0:
                f = A[i][col] / pv; Ai = A[i]
                for j in nz: Ai[j] = Ai[j] - f * rc[j]
                Ai[col] = 0
    x = [0] * nn
    for col in range(nn - 1, -1, -1):
        s = A[col][nn]
        for j in range(col + 1, nn):
            if A[col][j] != 0: s = s - A[col][j] * x[j]
        x[col] = s / A[col][col]
    return x

def transitions_bg(h, n, m, clique, eps, r, lam, nbg, fbg):
    """chunk transitions when the chunk is embedded in a population with nbg further vertices of fixed fitness fbg
    (the other, homogeneous chunk): Bd picks the reproducer with probability fitness / F_total, dB picks the dying vertex
    with probability 1 / N_total. (The embedded chunk is NOT the isolated chunk at the same lambda: the Bd/dB balance inside it
    depends on F_total / N_total.) Own code, same orbit lumping as dbta_lumped (state (k, c))."""
    Nc = h + n * m; Nt = Nc + nbg; eps = Fr(eps) if not isinstance(eps, float) else eps
    hh = 1 if clique else 0
    wH = hh * (h - 1) + n * m * eps; wB = (m - 1) + h * eps
    full = (h, tuple([0] * m + [n])); zero = (0, tuple([n] + [0] * m))
    T = {}
    for s in A3.states(h, n, m):
        if s in (full, zero): continue
        k, c = s
        MB = sum(j * c[j] for j in range(m + 1)); RB = n * m - MB; M = k + MB
        F = r * M + (Nc - M) + nbg * fbg
        out = {}
        def add(t, p):
            if p == 0: return
            out[t] = out.get(t, 0) + p
        one = 1 - lam
        if k > 0:
            pr = lam * r * k / F
            if hh and h - k > 0: add((k + 1, c), pr * (h - k) / wH)
            for j in range(m):
                if c[j]: add((k, A3.mv(c, j, +1)), pr * eps * c[j] * (m - j) / wH)
        if h - k > 0:
            pr = lam * (h - k) / F
            if hh and k > 0: add((k - 1, c), pr * k / wH)
            for j in range(1, m + 1):
                if c[j]: add((k, A3.mv(c, j, -1)), pr * eps * c[j] * j / wH)
        for j in range(m + 1):
            if not c[j]: continue
            if j > 0:
                pr = lam * r * c[j] * j / F
                if j < m: add((k, A3.mv(c, j, +1)), pr * (m - j) / wB)
                if h - k > 0: add((k + 1, c), pr * eps * (h - k) / wB)
            if j < m:
                pr = lam * c[j] * (m - j) / F
                if j > 0: add((k, A3.mv(c, j, -1)), pr * j / wB)
                if k > 0: add((k - 1, c), pr * eps * k / wB)
        if h - k > 0:
            mut = r * (hh * k + eps * MB); res = hh * (h - k - 1) + eps * RB
            add((k + 1, c), one * (h - k) / Nt * mut / (mut + res))
        if k > 0:
            mut = r * (hh * (k - 1) + eps * MB); res = hh * (h - k) + eps * RB
            add((k - 1, c), one * k / Nt * res / (mut + res))
        for j in range(m + 1):
            if not c[j]: continue
            if j < m:
                mut = r * (j + eps * k); res = (m - j - 1) + eps * (h - k)
                add((k, A3.mv(c, j, +1)), one * c[j] * (m - j) / Nt * mut / (mut + res))
            if j > 0:
                mut = r * (j - 1 + eps * k); res = (m - j) + eps * (h - k)
                add((k, A3.mv(c, j, -1)), one * c[j] * j / Nt * res / (mut + res))
        T[s] = out
    return T, full, zero

def chunk_exact(h, n, m, clique, eps, r, lam, nbg=0, fbg=1):
    """(phi_uniform, pi_hub, pi_blade, q_hub, q_blade) of the chunk embedded in nbg vertices of fitness fbg, exact Fractions.
    pi_x = P(mutants fill the chunk | single mutant at x); q_x = P(mutants fill the chunk | all mutant except x)."""
    T, full, zero = transitions_bg(h, n, m, clique, eps, r, lam, nbg, fbg)
    st = sorted(T); idx = {s: i for i, s in enumerate(st)}; nn = len(st)
    A = []
    for s in st:
        row = [0] * (nn + 1); tot = 0
        for t, p in T[s].items():
            tot = tot + p
            if t == full: row[nn] = row[nn] + p
            elif t != zero: row[idx[t]] = row[idx[t]] - p
        row[idx[s]] = row[idx[s]] + tot
        A.append(row)
    x = _gauss(A, nn)
    hubstart = (1, tuple([n] + [0] * m))
    bl = [0] * (m + 1); bl[0] = n - 1; bl[1] = 1; bladestart = (0, tuple(bl))
    ph = lambda s: (Fr(1) if s == full else Fr(0)) if s not in idx else x[idx[s]]
    N = h + n * m
    hubq = (h - 1, tuple([0] * m + [n]))
    bq = [0] * (m + 1); bq[m] = n - 1; bq[m - 1] = 1; bladeq = (h, tuple(bq))
    return ((h * ph(hubstart) + n * m * ph(bladestart)) / N, ph(hubstart), ph(bladestart), ph(hubq), ph(bladeq))

def kn_exact(N, r, lam):
    s, c, a = A2.complete(N)
    return A2.solve(s, c, a, r, lam)[0]

def limit_rho(B, F, uB, vF, r, lam, chunk=None):
    """separated-limit (t -> infinity) fixation probability of the two-chunk graph. B, F = (h, n, m, clique, eps).
    Leading t^-2 crossing rates (common factor t^-2 / s_u dropped; s_u = unscaled degree of u in A^Bd):
      X (A^Bd mutant, A^dB resident), F1 = r n1 + n2: mutant u->v by Bd  lam r / F1 ;  resident v->u by dB (u dies)  (1-lam) / (N r)
      Y (A^dB mutant, A^Bd resident), F2 = n1 + r n2: resident u->v by Bd lam / F2 ;  mutant v->u by dB (u dies)    (1-lam) r / N
    Chunk resolutions are computed EMBEDDED (other chunk = homogeneous background)."""
    chunk = chunk or chunk_exact
    n1 = B[0] + B[1] * B[2]; n2 = F[0] + F[1] * F[2]; N = n1 + n2
    iu = 1 if uB == 'hub' else 2; iv = 1 if vF == 'hub' else 2
    cB_res = chunk(*B, r, lam, n2, 1)          # A^Bd evolving, A^dB resident
    cB_mut = chunk(*B, r, lam, n2, r)          # A^Bd evolving, A^dB mutant
    cF_res = chunk(*F, r, lam, n1, 1)
    cF_mut = chunk(*F, r, lam, n1, r)
    phiB = cB_res[0]; phiF = cF_res[0]
    piF_v_bgmut = cF_mut[iv]                   # mutant at v invades resident A^dB, A^Bd mutant
    resB_u = 1 - cB_res[iu + 2]                # resident at u takes mutant A^Bd, A^dB resident
    piB_u_bgmut = cB_mut[iu]                   # mutant at u invades resident A^Bd, A^dB mutant
    resF_v = 1 - cF_res[iv + 2]                # resident at v takes mutant A^dB, A^Bd resident
    F1 = r * n1 + n2; F2 = n1 + r * n2
    a1 = lam * r / F1 * piF_v_bgmut; b1 = (1 - lam) / (N * r) * resB_u
    a2 = (1 - lam) * r / N * piB_u_bgmut; b2 = lam / F2 * resF_v
    P1 = a1 / (a1 + b1) if (a1 + b1) != 0 else 0
    P2 = a2 / (a2 + b2) if (a2 + b2) != 0 else 0
    return (n1 * phiB * P1 + n2 * phiF * P2) / N

def whole_graph(B, F, uB, vF, t):
    """B, F = (h, n, m, clique, eps). uB, vF in {'hub', 'blade'}. Returns list-of-dicts weights (Code B format), N1."""
    WB = A3.edges_weighted(*B); WF = A3.edges_weighted(*F)
    n1 = len(WB); N = n1 + len(WF); W = [dict() for _ in range(N)]
    for x in range(n1):
        for y, w in WB[x].items(): W[x][y] = w / t
    for x in range(len(WF)):
        for y, w in WF[x].items(): W[n1 + x][n1 + y] = w
    u = 0 if uB == 'hub' else B[0]
    v = n1 + (0 if vF == 'hub' else F[0])
    W[u][v] = Fr(1) / t ** 3; W[v][u] = Fr(1) / t ** 3
    return W, n1
