"""Self-similar profiles of the generalised Constantin-Lax-Majda (gCLM / Okamoto-Sakajo-Wunsch) model
    w_t + a u w_x = u_x w,   u_x = H w   (H: symbol -i sgn xi),
in the form w = (T-t)^{-1} W(x/(T-t)^beta).  Steady equation for odd W:
    (beta X + a U) W' = (HW - 1) W,   U(X) = int_0^X HW.
CCF (theta_t + (H theta) theta_x = 0 up to sign) is a = -1 with w = theta_x and beta = 1 + lambda.
Near X = 0, W ~ -sgn(X)|X|^k with k = (U1 - 1)/(beta + a U1), U1 = HW(0)  (local exponent, 'resonance degree').
Smooth (analytic) profiles: k odd integer.

Discretisation: log variable X = e^xi on the half line (odd extension), periodic FFT grid on [-L, L].
On odd functions H becomes a convolution in xi:  HW(e^xi) = (1/pi) int (coth(xi-eta) - 1) W(e^eta) d eta.
U/X = V(xi) = int_0^inf e^{-t} HW(xi - t) dt.  All linear maps are spectral (analytic symbols).
Exact check: a = 0 (CLM) has W = -2 r sin(phi)/(1 + 2 r cos(phi) + r^2), r = X^{1/beta}, phi = pi/(2 beta), k = 1/beta.
"""
import numpy as np


class Grid:
    def __init__(self, N, L):
        self.N, self.L = N, L
        self.h = 2 * L / N
        self.xi = -L + self.h * np.arange(N)
        self.i0 = N // 2
        sig = 2 * np.pi * np.fft.fftfreq(N, d=self.h)
        z = sig == 0
        sg = np.where(z, 1.0, sig)
        self.ghat = np.where(z, 0, -1j * np.pi / np.tanh(np.pi * sg / 2) + 2j / sg)
        self.ihat = np.where(z, 0, 1 / (1j * sg))
        self.dhat = 1j * sig
        self.dhat[N // 2] = 0
        self.ihat[N // 2] = 0
        self.ehat = 1 / (1 + 1j * sig)
        x = self.xi
        self.rho = 0.5 / np.cosh(x) ** 2
        self.step = (1 + np.tanh(x)) / 2
        self.s = (1 - np.tanh(x)) / 2
        self.Vs = np.exp(-x) * np.arctan(np.exp(x))
        self._mats = None

    def conv(self, f, hat):
        return np.fft.ifft(hat * np.fft.fft(f)).real

    def D(self, f):
        return self.conv(f, self.dhat)

    def Hil(self, W):
        I = self.h * W.sum()
        P = self.conv(W - I * self.rho, self.ihat)
        F = P - P[0] + I * self.step
        return (self.conv(W, self.ghat) + 2 * F - 2 * I) / np.pi

    def U1(self, W):
        return -2 / np.pi * self.h * W.sum()

    def V(self, W, HW=None):
        if HW is None:
            HW = self.Hil(W)
        u1 = self.U1(W)
        return u1 * self.Vs + self.conv(HW - u1 * self.s, self.ehat)

    def mats(self):
        if self._mats is None:
            E = np.eye(self.N)
            Hm = np.array([self.Hil(E[j]) for j in range(self.N)]).T
            Vm = np.array([self.V(E[j], Hm[:, j]) for j in range(self.N)]).T
            Dm = np.array([self.D(E[j]) for j in range(self.N)]).T
            u1 = -2 / np.pi * self.h * np.ones(self.N)
            self._mats = (Hm, Vm, Dm, u1)
        return self._mats


def residual(g, W, a, beta):
    HW = g.Hil(W)
    V = g.V(W, HW)
    return (beta + a * V) * g.D(W) - (HW - 1) * W, HW, V


def kexp(g, W, a, beta):
    u1 = g.U1(W)
    return (u1 - 1) / (beta + a * u1)


def clm_exact(g, beta):
    r = np.exp(g.xi / beta)
    phi = np.pi / (2 * beta)
    return -2 * r * np.sin(phi) / (1 + 2 * r * np.cos(phi) + r * r)


def newton(g, W, a, beta, kfix=None, tol=1e-11, maxit=25, verbose=False, wfix=None):
    """Mode A (kfix None): beta fixed, unknown W.  Mode B: k fixed, unknowns (W, beta).
    Extra rows: phase W_xi(0) = 0 ; in mode B also (U1 - 1) - k (beta + a U1) = 0.  Gauss-Newton (lstsq)."""
    Hm, Vm, Dm, u1row = g.mats()
    N = g.N
    hist = []
    for it in range(maxit):
        R, HW, V = residual(g, W, a, beta)
        DW = g.D(W)
        J = (beta + a * V)[:, None] * Dm + a * DW[:, None] * Vm - np.diag(HW - 1) - W[:, None] * Hm
        if wfix is None:
            rows = [R, [DW[g.i0]]]
            Jrows = [J, Dm[g.i0][None, :]]
        else:  # amplitude/position normalisation W(xi=0) = wfix (excludes the trivial solution W = 0)
            e0 = np.zeros(N); e0[g.i0] = 1.0
            rows = [R, [W[g.i0] - wfix]]
            Jrows = [J, e0[None, :]]
        if kfix is not None:
            u1 = g.U1(W)
            rows.append([(u1 - 1) - kfix * (beta + a * u1)])
            Jrows.append(((1 - kfix * a) * u1row)[None, :])
            colb = np.zeros(len(R) + 2)
            colb[:N] = DW
            colb[N] = 0
            colb[N + 1] = -kfix
            Jfull = np.hstack([np.vstack(Jrows), colb[:, None]])
        else:
            Jfull = np.vstack(Jrows)
        F = np.concatenate([np.atleast_1d(np.asarray(x, float)) for x in rows])
        nr = np.abs(F).max()
        hist.append(nr)
        if verbose:
            print(it, nr, beta, flush=True)
        if nr < tol or (it > 3 and nr < 1e-8 and nr > 0.3 * hist[-2]):
            return W, beta, nr, True
        if not np.isfinite(nr) or (it > 6 and nr > 1e3 * min(hist)):
            return W, beta, nr, False
        dx = np.linalg.lstsq(Jfull, -F, rcond=None)[0]
        # damping
        lam = 1.0
        for _ in range(8):
            Wn = W + lam * dx[:N]
            bn = beta + (lam * dx[N] if kfix is not None else 0.0)
            Rn = residual(g, Wn, a, bn)[0]
            if np.abs(Rn).max() < max(nr, 1e-14) * 1.2 or lam < 0.02:
                break
            lam /= 2
        W, beta = Wn, bn
    R = residual(g, W, a, beta)[0]
    nr = np.abs(R).max()
    return W, beta, nr, nr < 1e-8
