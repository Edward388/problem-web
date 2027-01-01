"""Merge code B pieces into results_B.csv (one line per shape, law, Phi) and print a summary."""
import os, json, glob, csv
import numpy as np
here = os.path.dirname(os.path.abspath(__file__))
import sys; sys.path.insert(0, here)
from fem import PHIS
from mesh import SHAPES, LEVELS
LAWS = ['P2', 'P05', 'Z', 'MM1', 'MM10', 'MMm05', 'LH1', 'LH10']
from fem import CONV_TOL
def load(fn):
    out = {}
    for l in open(fn):
        d = json.loads(l)
        if d['Phi'] in PHIS:
            d['converged'] = bool(d['res'] <= CONV_TOL*d['Phi']**2)
            out[d['Phi']] = d
    return out
slab = {}
for fn in glob.glob(os.path.join(here, 'out', 'slab_*.jsonl')):
    for l in open(fn):
        d = json.loads(l); slab[(d['law'], d['Phi'])] = d
rows = []; nunconv = 0; nunres = 0; nexc = 0; branchinfo = []
for sh in SHAPES:
    for law in LAWS:
        dirs = ['up', 'down'] if law == 'LH10' else ['up']
        R = {(lev, dr): load(os.path.join(here, 'out', '%s_%s_%s_%s.jsonl' % (sh, law, lev, dr))) for lev in 'cf' for dr in dirs}
        for Phi in PHIS:
            def best(lev):
                cands = [R[(lev, dr)][Phi] for dr in dirs if R[(lev, dr)][Phi]['converged']]
                allc = all(R[(lev, dr)][Phi]['converged'] for dr in dirs)
                if not cands: return max(R[(lev, dr)][Phi]['eta'] for dr in dirs), False
                return max(c['eta'] for c in cands), allc
            ef, cf = best('f'); ec, cc = best('c')
            if law == 'LH10':
                e_up, e_dn = R[('f', 'up')][Phi]['eta'], R[('f', 'down')][Phi]['eta']
                if abs(e_up - e_dn) > 1e-6: branchinfo.append((sh, Phi, e_up, e_dn))
            es = slab[(law, Phi)]['eta_slab']
            conv = cf and cc
            rows.append(dict(shape=sh, law=law, Phi=Phi, eta_fine='%.9f' % ef, eta_coarse='%.9f' % ec,
                             h_fine=LEVELS['f'][0], h_coarse=LEVELS['c'][0], converged=conv, eta_slab='%.10f' % es))
            E = abs(ef - ec)
            if not conv: nunconv += 1
            if not conv or 2*E > 0.02*es: nunres += 1
            elif ef > es + max(2e-4, 2*E): nexc += 1
with open(os.path.join(here, 'results_B.csv'), 'w', newline='') as fo:
    w = csv.DictWriter(fo, fieldnames=['shape', 'law', 'Phi', 'eta_fine', 'eta_coarse', 'h_fine', 'h_coarse', 'converged', 'eta_slab'])
    w.writeheader(); w.writerows(rows)
print('rows', len(rows), 'unconverged', nunconv, 'unresolved (incl. unconverged)', nunres, 'code-B-only EXCEEDS points', nexc)
print('LH10 fine up/down branches differing (>1e-6):', len(branchinfo))
for b in branchinfo: print('  ', b)
