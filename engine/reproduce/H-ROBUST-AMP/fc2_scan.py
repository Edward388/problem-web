#!/usr/bin/env python3
"""FC-2 scan (separated limit t -> infinity, Code F chunks): D_inf(lambda) = rho_inf(A) - rho(K_N) on a lambda grid.
usage: fc2_scan.py hB nB cliqueB epsB nF epsF r1,r2,... ngrid   -> one JSON line per (attachment, r)"""
import sys, os, json, math
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import fc2_core as C, fc2_chunkf as CF

_cache = {}
def cf(h, n, m, clique, eps, r, lam, nbg, fbg):
    key = (h, n, clique, eps, r, lam, nbg, fbg)
    if key not in _cache: _cache[key] = CF.chunk_float(h, n, clique, eps, r, lam, nbg, fbg)[:5]
    return _cache[key]

def kn_float(N, r, lam):
    s, p = 1.0, 1.0
    for i in range(1, N):
        F = r * i + N - i
        tp = lam * r * i / F * (N - i) / (N - 1) + (1 - lam) * (N - i) / N * r * i / (r * i + N - i - 1)
        tm = lam * (N - i) / F * i / (N - 1) + (1 - lam) * i / N * (N - i) / (r * (i - 1) + N - i)
        p *= tm / tp; s += p
    return 1.0 / s

def run(B, F, r, lams, atts):
    n1 = B[0] + 2 * B[1]; n2 = F[0] + 2 * F[1]; N = n1 + n2
    res = []
    for (uB, vF) in atts:
        Ds = []
        for lam in lams:
            rho = C.limit_rho(B, F, uB, vF, r, lam, chunk=cf)
            Ds.append(rho - kn_float(N, r, lam))
        i = min(range(len(Ds)), key=lambda j: Ds[j])
        res.append({"B": list(B[:2]) + [B[3], B[4]], "F": [F[1], F[4]], "N": N, "uB": uB, "vF": vF, "r": r,
                    "D0": Ds[0], "D1": Ds[-1], "Dmin": Ds[i], "lam_min": lams[i], "nneg": sum(1 for x in Ds if x <= 0),
                    "rel_min": Ds[i] / kn_float(N, r, lams[i]), "Ds": [round(x, 9) for x in Ds]})
    return res

if __name__ == "__main__":
    hB, nB, clB, epsB, nF, epsF = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3] == "1", float(sys.argv[4]), int(sys.argv[5]), float(sys.argv[6])
    rs = [float(x) for x in sys.argv[7].split(",")]; ng = int(sys.argv[8])
    atts = [(a, b) for a in ("hub", "blade") for b in ("hub", "blade")]
    if len(sys.argv) > 9: atts = [tuple(sys.argv[9].split(":"))]
    lams = [j / (ng - 1) for j in range(ng)]
    B = (hB, nB, 2, clB, epsB); F = (1, nF, 2, False, epsF)
    for r in rs:
        for row in run(B, F, r, lams, atts): print(json.dumps(row))
