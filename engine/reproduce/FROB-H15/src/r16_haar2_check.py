# Second implementation of 16.0a: enumerate ALL matrices mod 2^k (k = 4, 5), count tr = 0 and det = u mod 2^k, divide by count det = u; F = 2^k * ratio.
import numpy as np
for k in (4, 5):
    m = 1 << k; a = np.arange(m, dtype=np.int64)
    A, B, C, D = [x.ravel() for x in np.meshgrid(a, a, a, a, indexing='ij')]
    det = (A * D - B * C) % m; tr = (A + D) % m
    for name, mask in (('GL2', det % 2 == 1), ('G2', (A % 2 == 1) & (D % 2 == 1) & (B % 2 == 0) & (C % 2 == 0))):
        row = []
        for u in (1, 3, 5, 7):
            sel = mask & (det % 8 == u)
            row.append('%d:%.4f' % (u, m * ((sel & (tr == 0)).sum() / sel.sum())))
        print(k, name, ' '.join(row))
