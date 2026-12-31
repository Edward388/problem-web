"""Shared helpers for the H-FREE-BRACKETS well step 1: Cartan matrices, Witt numbers, primes."""
def mobius(n):
    m, q = 1, 2
    while q * q <= n:
        if n % q == 0:
            n //= q
            if n % q == 0: return 0
            m = -m
        q += 1
    return -m if n > 1 else m

def witt(g, k): return sum(mobius(d) * g ** (k // d) for d in range(1, k + 1) if k % d == 0) // k

def witt_cum(dim, g):
    out, c, L = [], 0, 0
    while True:
        L += 1; c += witt(g, L); out.append(min(dim, c))
        if c >= dim: return out

def cartan_E(r):
    """Bourbaki labelling: 1-3-4-5-...-r chain, 2 attached to 4. Returns symmetric r x r Cartan matrix (lists)."""
    A = [[2 if i == j else 0 for j in range(r)] for i in range(r)]
    edges = [(0, 2), (1, 3)] + [(k, k + 1) for k in range(2, r - 1)]
    for i, j in edges: A[i][j] = A[j][i] = -1
    return A

def is_prime(n):
    if n < 2: return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % q == 0: return n == q
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True
