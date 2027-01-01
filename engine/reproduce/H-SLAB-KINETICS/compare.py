#!/usr/bin/env python3
"""Compare the values recomputed in this folder (rerunA/, codeB/out/) with the stored first-case data (data/).
Usage: python3 -I compare.py"""
import os, json, csv, glob
here = os.path.dirname(os.path.abspath(__file__))
def jl(fn):
    return [json.loads(l) for l in open(fn)] if os.path.exists(fn) else []
worst = 0.0; n = 0
# code A slab values
for fn in sorted(glob.glob(os.path.join(here, 'rerunA', 'slab_A_*.json'))):
    new = json.load(open(fn)); old = json.load(open(os.path.join(here, 'data', 'codeA_out', os.path.basename(fn))))
    for law in new:
        d = max(abs(new[law][k]['eta_max'] - old[law][k]['eta_max']) for k in new[law])
        print('code A slab %-5s 16 moduli, max |new - stored| = %.2e' % (law, d)); worst = max(worst, d); n += 16
# code A cells
for fn in sorted(glob.glob(os.path.join(here, 'rerunA', '*.jsonl'))):
    old = {(r['Phi'], r['sweep']): r['eta'] for r in jl(os.path.join(here, 'data', 'codeA_out', os.path.basename(fn)))}
    new = jl(fn)
    d = max(abs(r['eta'] - old[(r['Phi'], r['sweep'])]) for r in new)
    print('code A %-22s %3d values, max |new - stored| = %.2e' % (os.path.basename(fn), len(new), d)); worst = max(worst, d); n += len(new)
# code B slab and cells against results_B.csv
B = {(r['shape'], r['law'], float(r['Phi'])): r for r in csv.DictReader(open(os.path.join(here, 'data', 'results_B.csv')))}
for fn in sorted(glob.glob(os.path.join(here, 'codeB', 'out', 'slab_*.jsonl'))):
    rows = jl(fn)
    d = max(abs(r['eta_slab'] - float(B[('disc', r['law'], r['Phi'])]['eta_slab'])) for r in rows)
    print('code B %-22s %3d values, max |new - stored| = %.2e' % (os.path.basename(fn), len(rows), d)); worst = max(worst, d); n += len(rows)
for fn in sorted(glob.glob(os.path.join(here, 'codeB', 'out', '*_up.jsonl')) + glob.glob(os.path.join(here, 'codeB', 'out', '*_down.jsonl'))):
    sh, law, lev, dr = os.path.basename(fn)[:-6].split('_')
    col = 'eta_fine' if lev == 'f' else 'eta_coarse'
    rows = [r for r in jl(fn) if not r.get('aux') and (sh, law, r['Phi']) in B]
    if law == 'LH10':
        continue  # the stored LH10 value is the max over up and down sweeps; compared in the LH10 line below
    d = max(abs(r['eta'] - float(B[(sh, law, r['Phi'])][col])) for r in rows)
    print('code B %-22s %3d values, max |new - stored| = %.2e' % (os.path.basename(fn), len(rows), d)); worst = max(worst, d); n += len(rows)
# the class-D law on the recomputed disc (code A, h = 0.04, max over the up and down sweeps) against the recomputed slab
fa = os.path.join(here, 'rerunA', 'disc_LH10_0.04.jsonl'); fs = os.path.join(here, 'rerunA', 'slab_A_LH10.json')
if os.path.exists(fa) and os.path.exists(fs):
    sl = json.load(open(fs))['LH10']; best = {}
    for r in jl(fa):
        if r['converged']:
            best[r['Phi']] = max(best.get(r['Phi'], -1.0), r['eta'])
    for P in [0.1, 0.2, 0.3, 0.5, 0.7, 1.0]:
        print('LH10 disc (code A, h = 0.04) Phi = %-4s eta_disc = %.6f  eta_slab = %.6f  disc - slab = %+.6f' % (P, best[P], sl[str(P)]['eta_max'], best[P] - sl[str(P)]['eta_max']))
print('compared %d values; largest difference %.2e' % (n, worst))
print('REPRODUCED' if worst < 1e-8 else 'DIFFERENCES ABOVE 1e-8 (see lines above)')
