
import numpy as np, sys
# F_H(u) = 2^k * P_H(tr = 0 mod 2^k | det = u mod 2^k); H = GL2(Z2) or Gamma(2) (= I mod 2)
for k in (5,6,7):
    m = 1<<k
    a = np.arange(m, dtype=np.int64)
    A, B, C = np.meshgrid(a, a, a, indexing='ij')
    det = (-(A*A) - B*C) % m   # matrix [[a,b],[c,-a]], trace 0
    unit = det % 2 == 1
    out = []
    for name, mask, size in (('GL2', unit, 6 * 16**(k-1)), ('G2', unit & (A % 2 == 1) & (B % 2 == 0) & (C % 2 == 0), 16**(k-1))):
        row = {}
        for u in range(1, 16, 2):
            cnt = int((mask & (det % 16 == u)).sum())
            # P(tr=0 and det = u mod 16) / P(det = u mod 16) ; P(det = u mod 16) = 1/8
            row[u] = (m * cnt / size) * 8
        out.append((name, row))
    for name, row in out:
        print(k, name, ' '.join('%d:%.4f' % (u, row[u]) for u in row))
