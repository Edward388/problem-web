"""kddsym2.py (window 6, round 4, 2026-12-16): matrix-free form of kddsym.py for larger K_{a,b}.
H acts on X (|Fock_A| x |Fock_B| matrix) as  H X = sum_{k,i} E^A_{ki} X (F_{ki})^T,  F_{ki} = sum_{l,j} <kl|P|ij> E^B_{lj}.
Restricted to total S_z = M by a mask (complement shifted up by SHIFT). Smallest eigenvalues by ARPACK (eigsh, SA).
Usage: python3 kddsym2.py a b [M] [nev]   ->  one line: K_a,b M dim lowest next...
"""
import sys, time, itertools, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla
from kddsym import spin_ops, pmax, fock

def main(a, b, M=1, nev=3):
    t0 = time.time()
    da, db = b, a
    P = pmax(da, db); nb = db + 1
    SA, EA = fock(da + 1, a); SB, EB = fock(db + 1, b)
    _, _, ma = spin_ops(da); _, _, mb = spin_ops(db)
    MA = np.array([sum(n * ma[k] for k, n in enumerate(st)) for st in SA])
    MB = np.array([sum(n * mb[k] for k, n in enumerate(st)) for st in SB])
    mask = (np.abs(MA[:, None] + MB[None, :] - M) < 1e-9)
    terms = []
    for k in range(da + 1):
        for i in range(da + 1):
            F = None
            for l in range(db + 1):
                for j in range(db + 1):
                    c = P[k * nb + l, i * nb + j]
                    if abs(c) < 1e-14: continue
                    F = c * EB[l, j] if F is None else F + c * EB[l, j]
            if F is not None and EA[k, i].nnz: terms.append((EA[k, i], F.T.tocsr()))
    nA, nB = len(SA), len(SB); SHIFT = float(a * b)
    def mv(v):
        X = v.reshape(nA, nB) * mask
        Y = np.zeros_like(X)
        for E, Ft in terms: Y += E @ (X @ Ft)          # (E (x) F) vec(X) = vec(E X F^T), Ft = F^T
        Y = Y * mask + SHIFT * v.reshape(nA, nB) * (~mask)
        return Y.ravel()
    op = sla.LinearOperator((nA * nB, nA * nB), matvec=mv, dtype=float)
    rng = np.random.default_rng(1); v0 = (rng.standard_normal((nA, nB)) * mask).ravel()
    w = np.sort(sla.eigsh(op, k=nev, which='SA', tol=1e-10, v0=v0, return_eigenvectors=False, maxiter=5000))
    print(f"K_{a},{b} M={M} sector_dim={int(mask.sum())} full_sym_dim={nA*nB} lowest={w[0]:.12f} next={' '.join('%.10f' % x for x in w[1:])} sec={time.time()-t0:.0f}", flush=True)

if __name__ == '__main__':
    a, b = int(sys.argv[1]), int(sys.argv[2]); M = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    nev = int(sys.argv[4]) if len(sys.argv) > 4 else 3
    main(a, b, M, nev)
