#!/usr/bin/env python3
"""W1A: second, independent flat counter (pure Python, exact) for vector configurations over F_p.
Flats of rank i = distinct closures cl(X) over all i-subsets X with rank i (every rank-i flat has a basis of size i).
Rank by Gaussian elimination mod p, closure by rank test element by element. Input: gfeval block format on stdin.
Prints W_0..W_4 and the sign of W3^2 - W2*W4. Meant for n <= 40 (C(n,4) closures)."""
import sys, itertools
def rank(vs, p):
    M = [list(v) for v in vs]; r = 0
    for c in range(5):
        piv = next((i for i in range(r, len(M)) if M[i][c] % p), None)
        if piv is None: continue
        M[r], M[piv] = M[piv], M[r]; inv = pow(M[r][c], p-2, p)
        M[r] = [x*inv % p for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] % p:
                f = M[i][c]; M[i] = [(x - f*y) % p for x, y in zip(M[i], M[r])]
        r += 1
    return r
def flats(V, p):
    n = len(V); W = [1]
    for i in range(1, 5):
        seen = set()
        for X in itertools.combinations(range(n), i):
            B = [V[j] for j in X]
            if rank(B, p) != i: continue
            cl = frozenset(j for j in range(n) if j in X or rank(B + [V[j]], p) == i)
            seen.add(cl)
        W.append(len(seen))
    return W
tok = sys.stdin.read().split(); k = 0
while k < len(tok):
    tag, p, n = tok[k], int(tok[k+1]), int(tok[k+2]); k += 3
    V = [[int(x) % p for x in tok[k+5*i:k+5*i+5]] for i in range(n)]; k += 5*n
    W = flats(V, p)
    print(tag, "W=", W, "W3^2-W2W4 =", W[3]**2 - W[2]*W[4], "COUNTEREXAMPLE" if W[3]**2 < W[2]*W[4] else "")
