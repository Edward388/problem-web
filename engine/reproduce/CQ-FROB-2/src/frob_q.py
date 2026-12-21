"""Well FROB: non-ordinary and p-rank-0 primes of genus-2 Jacobians over Q (same 300 LMFDB curves as M1, End over Qbar = Z).
Method A (all p <= PMAX): Hasse-Witt W from F^((p-1)/2) (code of m1_ss.py); non-ordinary iff det W = 0 mod p; p-rank 0 iff W^2 = 0.
Method B (p <= PB, independent): point counts over F_p, F_{p^2} give e1, e2; non-ordinary iff p | e2; p-rank 0 iff p | e1 and p | e2.
Usage: python3 frob_q.py curves.json PMAX PB first last
Output: NONORD label n_checked count primes... ; PRANK0 label count primes... ; MISMATCH label p (if A and B disagree) ; ALL DONE"""
import sys, json, numpy as np
from m1_ss import primes_upto, model, good, mulmod, chi_table
def hw(F, p):
    L = 2 * p; e = (p - 1) // 2
    base = np.array([x % p for x in F], dtype=np.int64); res = np.array([1], dtype=np.int64)
    while e:
        if e & 1: res = mulmod(res, base, p, L)
        e >>= 1
        if e: base = mulmod(base, base, p, L)
    c = lambda k: int(res[k]) if 0 <= k < len(res) else 0
    W = [[c(i * p - j) for j in (1, 2)] for i in (1, 2)]
    det0 = (W[0][0] * W[1][1] - W[0][1] * W[1][0]) % p == 0
    W2 = [[sum(W[i][k] * W[k][j] for k in range(2)) % p for j in range(2)] for i in range(2)]
    return det0, all(x == 0 for r in W2 for x in r)
def counts(F, p):
    chi = chi_table(p); deg = len(F) - 1; lead = F[-1] % p
    x = np.arange(p, dtype=np.int64); v = np.zeros(p, dtype=np.int64)
    for a in reversed(F): v = (v * x + a) % p
    N1 = p + int(chi[v].sum()) + (1 if deg == 5 else 1 + int(chi[lead]))
    d = next(z for z in range(2, p) if chi[z] == -1)
    A, B = np.meshgrid(np.arange(p, dtype=np.int64), np.arange(p, dtype=np.int64), indexing="ij"); A = A.ravel(); B = B.ravel()
    ra = np.zeros_like(A); rb = np.zeros_like(B)
    for c in reversed(F): ra, rb = (ra * A + (rb * B % p) * d + c) % p, (ra * B + rb * A) % p
    nrm = (ra * ra - d * (rb * rb % p)) % p
    N2 = p * p + int(np.where((ra == 0) & (rb == 0), 0, chi[nrm]).sum()) + (1 if deg == 5 else 2)
    s1 = p + 1 - N1; s2 = p * p + 1 - N2; e1 = s1; e2 = (s1 * s1 - s2) // 2
    return e2 % p == 0, e1 % p == 0 and e2 % p == 0
if __name__ == "__main__":
    data = json.load(open(sys.argv[1]))["data"]; P = int(sys.argv[2]); PB = int(sys.argv[3]); lo, hi = int(sys.argv[4]), int(sys.argv[5])
    for cv in data[lo:hi]:
        F = model(json.loads(cv["eqn"])); bad = cv["cond"]; no = []; r0 = []; n = 0
        for p in primes_upto(P):
            if p == 2 or bad % p == 0 or not good(F, p): continue
            n += 1; a = hw(F, p)
            if p <= PB:
                b = counts(F, p)
                if a != b: print("MISMATCH", cv["label"], p, a, b, flush=True)
            if a[0]: no.append(p)
            if a[1]: r0.append(p)
        print("NONORD", cv["label"], n, len(no), *no, flush=True)
        print("PRANK0", cv["label"], len(r0), *r0, flush=True)
    print("ALL DONE", flush=True)
