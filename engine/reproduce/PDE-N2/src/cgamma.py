"""Complex Gamma function (Lanczos, g = 7, n = 9), numpy only; relative accuracy ~1e-15 on the needed range."""
import numpy as np
_g = 7
_p = [0.99999999999980993, 676.5203681218851, -1259.1392167224028, 771.32342877765313, -176.61502916214059,
      12.507343278686905, -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7]

def G(z):
    z = np.asarray(z, dtype=complex)
    out = np.empty_like(z)
    refl = z.real < 0.5
    zr = z[refl]
    if zr.size:
        out[refl] = np.pi / (np.sin(np.pi * zr) * G(1 - zr))
    zz = z[~refl] - 1
    x = _p[0] + sum(_p[i] / (zz + i) for i in range(1, _g + 2))
    t = zz + _g + 0.5
    out[~refl] = np.sqrt(2 * np.pi) * t ** (zz + 0.5) * np.exp(-t) * x
    return out if out.shape else out[()]
