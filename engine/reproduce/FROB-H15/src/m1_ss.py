"""M1: p-rank-0 (= supersingular, genus 2) primes of genus-2 Jacobians with End = Z (LMFDB geom_end_alg = Q, Sato-Tate USp(4)).

Two independent methods (main window, 2026-12-18):
  A  Hasse-Witt matrix: for y^2 = F(x), deg F in {5,6}, W_ij = coeff of x^(i p - j) in F^((p-1)/2) mod p (i,j = 1,2);
     the Jacobian has p-rank 0 iff W W^(p) = W^2 = 0 mod p (entries lie in F_p).  Power computed by binary exponentiation,
     truncated at degree 2p, exact mod p via split FFT convolution.
  B  point counting over F_p and F_{p^2} (chi on F_{p^2} via the norm), giving e1, e2 of the Frobenius polynomial;
     p-rank 0 iff p | e1 and p | e2.
Usage: python3 m1_ss.py curves.json A PMAX [first last]   or   ... B PMAX [first last]
Output lines: CURVE label method pmax count primes...   and   CHECKED label primes_tested
For genus 2, p-rank 0 is equivalent to supersingular."""
import sys, json, numpy as np

def primes_upto(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i * i::i] = False
    return [int(x) for x in np.nonzero(s)[0]]

def model(eqn):
    f, h = eqn
    F = [0] * 7
    for i, a in enumerate(f): F[i] += 4 * a
    for i, a in enumerate(h):
        for j, b in enumerate(h): F[i + j] += a * b
    while F and F[-1] == 0: F.pop()
    return F

def pmod_trim(a):
    a = list(a)
    while a and a[-1] == 0: a.pop()
    return a

def pgcd_deg(a, b, p):
    a = pmod_trim([x % p for x in a]); b = pmod_trim([x % p for x in b])
    while b:
        inv = pow(b[-1], p - 2, p)
        while len(a) >= len(b):
            c = a[-1] * inv % p; s = len(a) - len(b)
            for i, x in enumerate(b): a[s + i] = (a[s + i] - c * x) % p
            a = pmod_trim(a)
        a, b = b, a
    return len(a) - 1

def good(F, p):
    Fp = [x % p for x in F]
    if len(pmod_trim(Fp)) - 1 not in (5, 6): return False
    dF = [i * F[i] for i in range(1, len(F))]
    return pgcd_deg(F, dF, p) == 0

def mulmod(a, b, p, L):
    """a*b mod p, truncated to length L; exact via 8-bit split FFT."""
    n = min(len(a) + len(b) - 1, L); m = 1
    while m < len(a) + len(b): m *= 2
    a0, a1 = a & 255, a >> 8; b0, b1 = b & 255, b >> 8
    fa0, fa1, fb0, fb1 = (np.fft.rfft(x.astype(np.float64), m) for x in (a0, a1, b0, b1))
    r = lambda X: np.rint(np.fft.irfft(X, m)[:n]).astype(np.int64) % p
    c00, c11, cm = r(fa0 * fb0), r(fa1 * fb1), r(fa0 * fb1 + fa1 * fb0)
    return (c00 + (cm * 256) % p + (c11 * 65536) % p) % p

def hasse_witt_prank0(F, p):
    L = 2 * p; e = (p - 1) // 2
    base = np.array([x % p for x in F], dtype=np.int64); res = np.array([1], dtype=np.int64)
    while e:
        if e & 1: res = mulmod(res, base, p, L)
        e >>= 1
        if e: base = mulmod(base, base, p, L)
    c = lambda k: int(res[k]) if 0 <= k < len(res) else 0
    W = [[c(i * p - j) for j in (1, 2)] for i in (1, 2)]
    W2 = [[sum(W[i][k] * W[k][j] for k in range(2)) % p for j in range(2)] for i in range(2)]
    return all(x == 0 for r in W2 for x in r)

def chi_table(p):
    t = -np.ones(p, dtype=np.int64); t[0] = 0
    t[(np.arange(1, p) ** 2) % p] = 1
    return t

def counts_prank0(F, p):
    chi = chi_table(p); deg = len(F) - 1; lead = F[-1] % p
    x = np.arange(p, dtype=np.int64); v = np.zeros(p, dtype=np.int64)
    for a in reversed(F): v = (v * x + a) % p
    inf1 = 1 if deg == 5 else 1 + int(chi[lead])
    N1 = p + int(chi[v].sum()) + inf1
    d = next(z for z in range(2, p) if chi[z] == -1)
    A, B = np.meshgrid(np.arange(p, dtype=np.int64), np.arange(p, dtype=np.int64), indexing="ij"); A = A.ravel(); B = B.ravel()
    ra = np.zeros_like(A); rb = np.zeros_like(B)
    for c in reversed(F):                         # Horner in F_p[sqrt d]: (ra + rb s)(A + B s) + c
        ra, rb = (ra * A + (rb * B % p) * d + c) % p, (ra * B + rb * A) % p
    nrm = (ra * ra - d * (rb * rb % p)) % p
    chi2 = np.where((ra == 0) & (rb == 0), 0, chi[nrm])
    inf2 = 1 if deg == 5 else 2                    # lead is a square in F_{p^2}
    N2 = p * p + int(chi2.sum()) + inf2
    s1 = p + 1 - N1; s2 = p * p + 1 - N2
    e1 = s1; e2 = (s1 * s1 - s2) // 2
    return e1 % p == 0 and e2 % p == 0

if __name__ == "__main__":
    data = json.load(open(sys.argv[1]))["data"]; meth = sys.argv[2]; P = int(sys.argv[3])
    lo, hi = (int(sys.argv[4]), int(sys.argv[5])) if len(sys.argv) > 5 else (0, len(data))
    test = hasse_witt_prank0 if meth == "A" else counts_prank0
    for cv in data[lo:hi]:
        F = model(json.loads(cv["eqn"])); bad = cv["cond"]
        hits = []; n = 0
        for p in primes_upto(P):
            if p == 2 or bad % p == 0 or not good(F, p): continue
            n += 1
            if test(F, p): hits.append(p)
        print("CURVE", cv["label"], meth, P, len(hits), *hits, flush=True)
        print("CHECKED", cv["label"], n, flush=True)
    print("ALL DONE", flush=True)
