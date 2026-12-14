"""PDE-D2 check, analysis: (i) beta_dyn(tau) against beta_0 of the profile solver; (ii) local log-slope
s(xi) = d log|Om| / d xi of the evolved rescaled solution (snapshots tau = 10..40) on the region already reached by
the self-similar front, compared with -1/beta_0 (Hoelder exponent of theta at T = 1 + plateau slope);
(iii) the same local slope for the converged profiles of d2prof.py."""
import numpy as np, json, glob, re
B0 = {}
for f in sorted(glob.glob('d2/prof_*.json')):
    r = json.load(open(f)); b = float(re.findall(r'[-0-9.e+]+', r['beta'])[-1]) if 'float' in r['beta'] else float(r['beta'])
    B0.setdefault(r['a'], []).append((r['N'], r['Ll'], r['Lr'], b))
for a in sorted(B0):
    print('PROF a=%g' % a, ' '.join('N%d[%g,%g]:%.15f' % t for t in B0[a]))
def best(a):
    return sorted(B0[a], key=lambda t: (-t[1], -t[0]))[0][3]
for f in sorted(glob.glob('dyn/dyn_*.jsonl')):
    a = float(re.search(r'dyn_a([-+0-9.]+)_', f).group(1))
    rs = [json.loads(l) for l in open(f)]
    b0 = best(a) if a in B0 else 1.0
    pts = {round(r['tau']): r['beta'] for r in rs if abs(r['tau'] - round(r['tau'])) < 0.26}
    dev = [(abs(r['beta'] - b0), r['tau']) for r in rs if r['tau'] > 5]
    m = min(dev)
    print('DYN', f.split('/')[-1], 'beta0=%.12f' % b0,
          ' '.join('t%d:%.10f' % (t, pts[t]) for t in (5, 10, 15, 20, 25, 30, 35, 40, 45, 50) if t in pts),
          'min|dev|=%.2e at tau=%.1f' % m)
for f in sorted(glob.glob('dyn/snap_*.npz')):
    a = float(re.search(r'snap_a([-+0-9.]+)_', f).group(1)); b0 = best(a) if a in B0 else 1.0
    Lr = float(re.search(r'_L[0-9.]+_([0-9.]+)\.npz', f).group(1))
    d = np.load(f); x = d['xi']
    for key in sorted([k for k in d.files if k.startswith('t')], key=lambda s: int(s[1:])):
        tau = int(key[1:]);
        if tau < 20: continue
        Om = d[key]; s = np.gradient(np.log(np.abs(Om) + 1e-300), x)
        hi = min(b0 * tau - 25, Lr - 25)
        out = []
        for c in (5, 10, 15, 20, 30, 40, 50, 60, 70):
            if c + 2 < hi:
                sel = (x > c - 2) & (x < c + 2); out.append('%g:%.5f' % (c, s[sel].mean()))
        print('SLOPE', f.split('/')[-1], key, '-1/beta0=%.5f' % (-1 / b0), ' '.join(out))
for f in sorted(glob.glob('d2/W_*N4096*.npy')):
    x, W = np.load(f); a = float(re.search(r'W_a([-+0-9.]+)_', f).group(1)); b0 = best(a)
    s = np.gradient(np.log(np.abs(W) + 1e-300), x)
    print('PSLOPE', f.split('/')[-1], '-1/beta0=%.6f' % (-1 / b0),
          ' '.join('%g:%.6f' % (c, s[(x > c - 1) & (x < c + 1)].mean()) for c in (5, 10, 20, 30, 40, 50, 60) if c < x[-1] - 15))
