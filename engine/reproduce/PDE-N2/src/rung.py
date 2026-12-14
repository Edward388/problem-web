"""Smooth self-similar profiles of gCLM vanishing to odd order k at the origin ('rung k'), inviscid or
dissipation-balanced, on the log grid with an exact leading part:
    W = c * B_k + r,   B_k = Re sum_m e_m (x+i)^{-m}  (odd, B_k ~ x^k at 0, chosen in closed form),
r on the grid (r ~ x^{k+2} at the left end, constraint r[0] = 0).  H, U/X, x d/dx and Lambda^s of B_k are exact
(boundary values of functions analytic in the upper half plane):  H(Re F) = Im F,
Lambda^s (x+i)^{-m} = Gamma(m+s)/Gamma(m) i^s (x+i)^{-m-s}.
Equation:  (beta + a V) W_xi - (HW - 1) W + nu Lambda^s W = 0   (nu = 0: inviscid; else beta = 1/s).
Unknowns: r (N), c, and beta (mode inv) or nu (mode vis).  Rows: residual (N), phase W_xi(0) = 0, r[0] = 0."""
import numpy as np, sys, json, os
from math import comb
from cgamma import G
from ladder import Grid

def binom_neg(m, j):  # binom(-m, j)
    return (-1) ** j * comb(m + j - 1, j)

class Rung:
    def __init__(self, k, N, Ll, Lr):
        self.k = k; self.N = N
        g = Grid(N, (Ll + Lr) / 2); sh = (Lr - Ll) / 2
        g.xi = g.xi + sh; x = g.xi
        g.rho = 0.5 / np.cosh(x) ** 2; g.step = (1 + np.tanh(x)) / 2; g.s = (1 - np.tanh(x)) / 2
        g.Vs = np.exp(-x) * np.arctan(np.exp(x))
        self.g = g; self.xi = x; self.X = np.exp(x); self.i0 = int(np.argmin(np.abs(x)))
        # basis: odd O_m = Re(eps_m (x+i)^{-m}), eps_m = 1 (m odd), -1j (m even); combine m = 1..(k+1)/2
        ms = list(range(1, (k + 1) // 2 + 1))
        eps = {m: (1 if m % 2 else -1j) for m in ms}
        # Taylor coefficient of x^j in O_m: Re(eps_m binom(-m,j) i^{-m-j})
        tc = lambda m, j: (eps[m] * binom_neg(m, j) * (1j) ** (-m - j)).real
        rows = [[tc(m, j) for m in ms] for j in range(1, k + 1, 2)]  # j = 1,3,...,k
        rhs = np.zeros(len(rows)); rhs[-1] = 1.0
        coef = np.linalg.solve(np.array(rows), rhs)
        self.terms = [(m, coef[i] * eps[m]) for i, m in enumerate(ms)]
        X = self.X; small = X < 0.5; self.small = small
        self.B = self._eval(lambda e, J: 1.0 + 0 * J, 0.0).real
        self.HB = self._eval(lambda e, J: 1.0 + 0 * J, 0.0).imag
        self.DB = self._eval(lambda e, J: J, 0.0, deriv=True).real
        Uv = self._eval(None, 0.0, anti=True).imag
        self.VB = Uv / X
        self.U1B = float(sum(c * (1j) ** (-m) for m, c in self.terms).imag)
        self.sig = 2 * np.pi * np.fft.fftfreq(N, d=g.h)
        self._lam = {}; self._mats = None
        # sanity: B ~ x^k at the left end
        self.lead = self.B[0] / self.X[0] ** k

    def _eval(self, wfun, s, deriv=False, anti=False, nterm=90):
        """sum_m c_m Gm (x+i)^{-m-s} (Gm = Gamma(m+s)/Gamma(m) i^s if s>0), or x d/dx of it, or int_0^x of it;
        closed form for x >= 0.5, power series (generalised binomial) for x < 0.5 to avoid cancellation."""
        X = self.X; z = X + 1j; small = X < 0.5
        out = np.zeros(len(X), complex)
        for m, c in self.terms:
            fac = c * (G(m + s) / G(m) * (1j) ** s if s > 0 else 1.0)
            e = m + s
            big = ~small
            if anti:
                if abs(e - 1) < 1e-14:
                    out[big] += fac * (np.log(z[big]) - np.log(1j))
                else:
                    out[big] += fac * (z[big] ** (1 - e) - (1j) ** (1 - e)) / (1 - e)
            elif deriv:
                out[big] += fac * (-e) * X[big] * z[big] ** (-e - 1)
            else:
                out[big] += fac * z[big] ** (-e)
        # series part, coefficients combined over m (real parts of orders < k vanish exactly by construction)
        xs = X[small]; C = np.zeros(nterm, complex)
        for m, c in self.terms:
            fac = c * (G(m + s) / G(m) * (1j) ** s if s > 0 else 1.0)
            e = m + s; bj = 1.0 + 0j
            for j in range(nterm):
                C[j] += fac * bj * np.exp(-1j * np.pi * (e + j) / 2)
                bj = bj * (-e - j) / (j + 1)
        if s == 0:
            C[:self.k] = 1j * C[:self.k].imag
        acc = np.zeros(len(xs), complex)
        for j in range(nterm):
            if anti: acc += C[j] * xs ** (j + 1) / (j + 1)
            elif deriv: acc += C[j] * j * xs ** j
            else: acc += C[j] * xs ** j
        out[small] = acc
        return out

    def lamB(self, s):
        return self._eval(None, s).real

    def lam_r(self, r, s):
        if s not in self._lam:
            p = 1j * self.sig
            mm = G(1 + p) * np.cos(np.pi * p / 2) / (G(1 + p - s) * np.cos(np.pi * (p - s) / 2))
            mm[self.N // 2] = mm[self.N // 2].real
            self._lam = {s: (mm, self.lamB(s))}
        mm = self._lam[s][0]
        return np.exp(-s * self.xi) * np.fft.ifft(mm * np.fft.fft(r)).real

    def ops(self, c, r):
        g = self.g
        HW = c * self.HB + g.Hil(r); V = c * self.VB + g.V(r); DW = c * self.DB + g.D(r)
        return HW, V, DW

    def mats(self):
        if self._mats is None:
            E = np.eye(self.N); g = self.g
            Hm = np.array([g.Hil(E[j]) for j in range(self.N)]).T
            Vm = np.array([g.V(E[j], Hm[:, j]) for j in range(self.N)]).T
            Dm = np.array([g.D(E[j]) for j in range(self.N)]).T
            self._mats = (Hm, Vm, Dm)
        return self._mats

    def lmat(self, s):
        key = ('L', s)
        if getattr(self, '_lkey', None) != key:
            E = np.eye(self.N)
            self._lm = np.array([self.lam_r(E[j], s) for j in range(self.N)]).T; self._lkey = key
        return self._lm

    def residual(self, c, r, a, beta, nu, s):
        HW, V, DW = self.ops(c, r); W = c * self.B + r
        R = (beta + a * V) * DW - (HW - 1) * W
        if nu != 0: R = R + nu * (c * self._lamBs(s) + self.lam_r(r, s))
        return R, HW, V, DW, W

    def _lamBs(self, s):
        self.lam_r(np.zeros(self.N), s)
        return self._lam[s][1]

    def newton(self, c, r, a, beta, nu, s, mode, maxit=30, tol=1e-11):
        Hm, Vm, Dm = self.mats(); N = self.N; hist = []
        for it in range(maxit):
            R, HW, V, DW, W = self.residual(c, r, a, beta, nu, s)
            nr = max(np.abs(R).max(), abs(r[0])); hist.append(nr)
            if nr < tol or (it > 4 and nr < 1e-8 and nr > 0.3 * hist[-2]): return c, r, beta, nu, nr, True
            if not np.isfinite(nr) or (it > 8 and nr > 1e3 * min(hist)): break
            A = (beta + a * V)
            Jr = A[:, None] * Dm + a * DW[:, None] * Vm - np.diag(HW - 1) - W[:, None] * Hm
            Jc = A * self.DB + a * DW * self.VB - (HW - 1) * self.B - W * self.HB
            if nu != 0 or mode == 'vis':
                Jr = Jr + nu * self.lmat(s); Jc = Jc + nu * self._lamBs(s)
            colp = DW if mode == 'inv' else (c * self._lamBs(s) + self.lam_r(r, s))
            # c is held fixed (it fixes the spatial scale and excludes W = 0); unknowns r and beta (or nu)
            F = np.concatenate([R, [r[0]]])
            M = np.zeros((N + 1, N + 1))
            M[:N, :N] = Jr; M[:N, N] = colp
            M[N, 0] = 1.0
            dx = np.linalg.solve(M, -F)
            lam = 1.0
            for _ in range(6):
                rn = r + lam * dx[:N]; cn = c
                bn, nn = (beta + lam * dx[N], nu) if mode == 'inv' else (beta, nu + lam * dx[N])
                if np.abs(self.residual(cn, rn, a, bn, nn, s)[0]).max() < 1.2 * nr or lam < 0.05: break
                lam /= 2
            c, r, beta, nu = cn, rn, bn, nn
        return c, r, beta, nu, hist[-1], False

def test():
    for k in (1, 3, 5):
        o = Rung(k, 1024, 12, 60)
        # check closed forms against the spectral operators on B (B itself decays only like 1/x: compare in the middle)
        HB = o.g.Hil(o.B); mid = slice(o.N // 4, 3 * o.N // 4)
        print('k', k, 'lead', o.lead, 'H err(mid)', np.abs(HB - o.HB)[mid].max(), 'U1B', o.U1B, 'HB[0]', o.HB[0],
              'D err', np.abs(o.g.D(o.B) - o.DB)[mid].max())

if __name__ == '__main__' and sys.argv[1] == 'test':
    test()
