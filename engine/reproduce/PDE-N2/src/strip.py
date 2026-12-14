import numpy as np
def strip_width(W, h):
    """Estimate the half-width of the analyticity strip of W(xi) from the exponential decay of |FFT|."""
    N = len(W)
    F = np.abs(np.fft.rfft(W)); sig = 2 * np.pi * np.fft.rfftfreq(N, d=h)
    F /= F.max()
    m = (F < 1e-3) & (F > 1e-13)
    if m.sum() < 8: return np.nan
    p = np.polyfit(sig[m], np.log(F[m]), 1)
    return -p[0]
