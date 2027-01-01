"""Validation of code B. (1) f = u: disc (R = 2) exact eta = 2 I1(2 Phi)/(2 Phi I0(2 Phi)); slab exact tanh(Phi)/Phi.
(2) Z (obstacle) on the disc: exact eta = 1 for Phi <= 1, else 1 - rho^2/4 with
    Phi^2/4 (4 - rho^2) - Phi^2 rho^2/2 ln(2/rho) = 1.  (3) slab Z: 1 (Phi <= sqrt 2), sqrt(2)/Phi; slab P05 dead core sqrt(4/3)/Phi (Phi >= sqrt 12)."""
import sys, os, json, glob, numpy as np
from scipy.special import i0e, i1e
from scipy.optimize import brentq
here = os.path.dirname(os.path.abspath(__file__))
def rows(fn): return [json.loads(l) for l in open(fn) if not json.loads(l).get('aux')]
def zdisc(P):
    if P <= 1: return 1.0
    rho = brentq(lambda r: P**2/4*(4-r*r) - P**2*r*r/2*np.log(2/r) - 1, 1e-12, 2-1e-14)
    return 1 - rho**2/4
mx = {}
for law, exact in [('LIN', lambda P: 2*i1e(2*P)/(2*P*i0e(2*P))), ('Z', zdisc)]:
    for lev in ['c', 'f']:
        errs = []
        for d in rows(os.path.join(here, 'out', 'disc_%s_%s_up.jsonl' % (law, lev))):
            ex = exact(d['Phi']); errs.append(abs(d['eta']-ex))
            print('disc', law, lev, d['Phi'], '%.8f exact %.8f err %+.2e' % (d['eta'], ex, d['eta']-ex))
        mx[(law, lev)] = max(errs)
sl = {}
for fn in glob.glob(os.path.join(here, 'out', 'slab_*.jsonl')):
    for l in open(fn):
        d = json.loads(l); sl[(d['law'], d['Phi'])] = d['eta_slab']
es = []
for (law, P), e in sorted(sl.items()):
    if law == 'LIN': es.append(abs(e - np.tanh(P)/P))
    if law == 'Z': es.append(abs(e - (1.0 if P <= np.sqrt(2) else np.sqrt(2)/P)))
    if law == 'P05' and P >= np.sqrt(12): es.append(abs(e - np.sqrt(4/3)/P))
for k, e in mx.items(): print('max |err| disc %s level %s: %.2e' % (k[0], k[1], e))
print('max |err| slab (LIN all Phi, Z all Phi, P05 dead core): %.2e' % max(es))
