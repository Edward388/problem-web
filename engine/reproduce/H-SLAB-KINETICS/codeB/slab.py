"""Code B slab (-1,1), u(+-1) = 1: shooting from the centre x = 0 in the log variable w = ln u
(w'' + w'^2 = Phi^2 f(e^w) e^{-w}, w(0) = ln c, w'(0) = 0), scipy solve_ivp DOP853 rtol = atol = 1e-12.
All roots of G(c) = w(1; c) are bracketed on a grid of ln c in [-700, 0) and refined by brentq;
eta = (1/2) int f(u) dx = u'(1)/Phi^2 = w'(1)/Phi^2 at a root. Dead core (P05, Z): exists iff G(0+) >= 0
(tested at ln c = -60); then eta_dead = sqrt(2 F(1))/Phi (first integral, F(1) = 2/3 for P05, 1 for Z).
eta_slab = max over all steady states found.  Usage: python3 slab.py LAW [i0 i1]  -> out/slab_LAW_i0_i1.jsonl (Phi indices i0..i1-1)"""
import sys, os, json, numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fem import PHIS

def g_over_u(name):   # f(u)/u as a function of w = ln u
    return {
        'LIN': lambda w: 1.0,
        'P2': lambda w: np.exp(w),
        'P05': lambda w: np.exp(-0.5*w),
        'Z': lambda w: np.exp(-w),
        'MM1': lambda w: 2/(1+np.exp(w)),
        'MM10': lambda w: 11/(1+10*np.exp(w)),
        'MMm05': lambda w: 0.5/(1-0.5*np.exp(w)),
        'LH1': lambda w: 4/(1+np.exp(w))**2,
        'LH10': lambda w: 121/(1+10*np.exp(w))**2,
    }[name]

WCAP = np.log(1.5)

def shoot(name, Phi, w0):
    q = g_over_u(name)
    def rhs(x, y): return [y[1], Phi**2*q(y[0]) - y[1]**2]
    ev = lambda x, y: y[0] - WCAP; ev.terminal = True; ev.direction = 1
    s = solve_ivp(rhs, (0, 1), [w0, 0.0], method='DOP853', rtol=1e-12, atol=1e-12, events=ev)
    if s.status == 1: return 1.0, np.nan      # passed u = 1.5 before x = 1
    return s.y[0, -1], s.y[1, -1]

def shoot_u(name, Phi, lnc):
    """dead-core laws: shoot in u itself (u'' = Phi^2 f(u), u(0) = c, u'(0) = 0); returns (ln u(1), u'(1)/u(1))"""
    f = (lambda u: np.sqrt(max(u, 0.0))) if name == 'P05' else (lambda u: 1.0 if u > 0 else 0.0)
    def rhs(x, y): return [y[1], Phi**2*f(y[0])]
    ev = lambda x, y: y[0] - 1.5; ev.terminal = True; ev.direction = 1
    s = solve_ivp(rhs, (0, 1), [np.exp(lnc), 0.0], method='DOP853', rtol=1e-12, atol=1e-15, events=ev)
    if s.status == 1: return 1.0, np.nan
    return np.log(s.y[0, -1]), s.y[1, -1]/s.y[0, -1]

def solve_law(name, Phi):
    deadcore = name in ('P05', 'Z')
    lo = -60.0 if deadcore else -700.0
    grid = np.unique(np.r_[np.linspace(lo, -20, 120), -np.geomspace(20, 1e-9, 300)])
    sh = shoot_u if deadcore else shoot
    if deadcore: grid = np.unique(np.r_[np.linspace(lo, -5, 40), -np.geomspace(5, 1e-9, 120)])
    G = np.array([sh(name, Phi, w)[0] for w in grid])
    states = []
    for i in range(len(grid)-1):
        if np.sign(G[i]) != np.sign(G[i+1]):
            w = brentq(lambda z: sh(name, Phi, z)[0], grid[i], grid[i+1], xtol=1e-14, rtol=1e-15)
            w1, p1 = sh(name, Phi, w)
            states.append(dict(kind='root', lnc=w, eta=p1/Phi**2, resid=w1))
    if deadcore and G[0] > 0:
        F1 = 2.0/3.0 if name == 'P05' else 1.0
        states.append(dict(kind='deadcore', lnc=None, eta=np.sqrt(2*F1)/Phi, resid=0.0))
    return states

if __name__ == '__main__':
    here = os.path.dirname(os.path.abspath(__file__))
    name = sys.argv[1]
    i0, i1 = (int(sys.argv[2]), int(sys.argv[3])) if len(sys.argv) > 3 else (0, len(PHIS))
    fn = os.path.join(here, 'out', 'slab_%s_%02d_%02d.jsonl' % (name, i0, i1))
    if True:
        with open(fn, 'w') as fo:
            for Phi in PHIS[i0:i1]:
                st = solve_law(name, Phi)
                rec = dict(law=name, Phi=Phi, nstates=len(st), eta_slab=max(s['eta'] for s in st) if st else None, states=st)
                if name == 'LIN': rec['exact'] = np.tanh(Phi)/Phi
                fo.write(json.dumps(rec) + '\n'); print(json.dumps(rec), flush=True)
