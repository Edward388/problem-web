"""PDE-D2 check, part 2: dynamic rescaling evolution of gCLM  w_t + a u w_x = u_x w, u_x = H w, from
w0 = theta0', theta0 = 1/(1+x^2) (odd w), in the log variable X = e^xi.  Write w = A(t) Om(x / l(t), tau),
dtau = A dt.  Then  Om_tau = -cw Om + (cl - a V) Om_xi + (H Om) Om,  cw = A'/A^2, cl = l'/(l A).
Normalisations: slope at the origin fixed  =>  cw - cl = (1 - a) U1 ;  int Om dxi fixed (equivalently U1)  =>
cw = (a int V_xi Om + int (H Om) Om) / int Om.  Self-similar limit: beta_dyn = -cl / cw.
Right-end sponge kills the outgoing far field before it wraps.  RK4, fixed step.
Measured independently of the profile solver: beta_dyn(tau) and the far-field log-slope of Om in the region
already reached by the self-similar front (Hoelder exponent of theta at T = 1 + slope).
usage: dynres.py a N Ll Lr tauend dt"""
import numpy as np, sys, json, os
from ladder import Grid

a = float(sys.argv[1]); N = int(sys.argv[2]); Ll = float(sys.argv[3]); Lr = float(sys.argv[4])
tauend = float(sys.argv[5]); dt = float(sys.argv[6])
os.makedirs('dyn', exist_ok=True)
tag = 'a%+.3f_N%d_L%g_%g' % (a, N, Ll, Lr)
g = Grid(N, (Ll + Lr) / 2); sh = (Lr - Ll) / 2
g.xi = g.xi + sh; x = g.xi
g.rho = 0.5 / np.cosh(x) ** 2; g.step = (1 + np.tanh(x)) / 2; g.s = (1 - np.tanh(x)) / 2
g.Vs = np.exp(-x) * np.arctan(np.exp(x)); g.i0 = int(np.argmin(np.abs(x)))
X = np.exp(np.minimum(x, 300))
Om = -2 * X / (1 + X * X) ** 2
Om[x > 250] = 0.0
sponge = 2.0 * np.clip((x - (Lr - 15)) / 15, 0, 1) ** 2
# filter (2/3-type smooth exponential filter) to control aliasing in the quadratic terms
sig = np.abs(np.fft.fftfreq(N)) * 2
filt = np.exp(-36 * sig ** 36)

def rhs(Om):
    HW = g.Hil(Om); V = g.V(Om, HW); D = g.D(Om)
    I = Om.sum()
    cw = (a * (g.D(V) * Om).sum() + (HW * Om).sum()) / I
    cl = cw - (1 - a) * g.U1(Om)
    return -cw * Om + (cl - a * V) * D + HW * Om - sponge * Om, cw, cl

out = open('dyn/dyn_%s.jsonl' % tag, 'w')
tau = 0.0; nstep = int(round(tauend / dt)); every = max(1, int(round(0.5 / dt)))
snaps = {}
for n in range(nstep + 1):
    if n % every == 0:
        k1, cw, cl = rhs(Om)
        beta = -cl / cw
        front = beta * tau  # log-position the self-similar region has reached (approx.)
        sl = None
        lo, hi = 8.0, min(front - 12.0, Lr - 20.0)
        sel = (x > lo) & (x < hi)
        if sel.sum() > 20:
            sl = float(np.polyfit(x[sel], np.log(np.abs(Om[sel]) + 1e-300), 1)[0])
        rec = dict(tau=round(tau, 4), cw=cw, cl=cl, beta=beta, dOm=float(np.abs(k1).max() * dt), farslope=sl,
                   win=[lo, hi], norm_cw=sl * beta if sl else None, mu_far=(1 + sl) if sl else None,
                   tailL=float(abs(Om[0])), maxOm=float(np.abs(Om).max()))
        print(json.dumps(rec), file=out, flush=True)
        if not np.isfinite(cw): break
        if n % int(round(10 / dt)) == 0 or n == nstep: snaps['t%d' % int(round(tau))] = Om.copy()
    if n == nstep: break
    k1 = rhs(Om)[0]
    k2 = rhs(Om + 0.5 * dt * k1)[0]
    k3 = rhs(Om + 0.5 * dt * k2)[0]
    k4 = rhs(Om + dt * k3)[0]
    Om = Om + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    Om = np.fft.ifft(filt * np.fft.fft(Om)).real
    tau += dt
np.savez('dyn/snap_%s.npz' % tag, xi=x, **snaps)
