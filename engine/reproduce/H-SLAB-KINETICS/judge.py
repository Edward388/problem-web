#!/usr/bin/env python3
"""Judge H-SLAB-KINETICS first case by the rule committed in PREDICTION.md Sec. 2.
Usage: python3 -I judge.py CODEA_OUTDIR HA_FINE HA_COARSE [CODEB_CSV] > verdicts.json"""
import sys, json, glob, csv, os
GRID = [0.1, 0.2, 0.3, 0.5, 0.7, 1.0, 1.2, 1.4, 1.7, 2.0, 2.5, 3.0, 4.0, 5.0, 7.0, 10.0]
SHAPES = ['disc', 'square', 'tri', 'ell2', 'ell4', 'hex']
LAWS = ['P2', 'P05', 'Z', 'MM1', 'MM10', 'MMm05', 'LH1', 'LH10']
odA, hf, hc = sys.argv[1], sys.argv[2], sys.argv[3]
csvB = sys.argv[4] if len(sys.argv) > 4 else None
slabA = json.load(open(os.path.join(odA, 'slab_A.json')))

def loadA(shape, law, h):
    best = {}
    fn = os.path.join(odA, f'{shape}_{law}_{h}.jsonl')
    if not os.path.exists(fn):
        return best
    for line in open(fn):
        r = json.loads(line)
        P = r['Phi']
        if law != 'Z':
            # acceptance: row-scaled residual below 1e-10 in units of u (the solver itself iterates to 1e-12; sqrt-type
            # laws stall at 1e-12..5e-12, far below the discretisation error). Z: primal-dual active set, exact termination.
            r['converged'] = r['resid'] < 1e-10
        if r['converged']:
            if P not in best or not best[P][1] or r['eta'] > best[P][0]:
                best[P] = (r['eta'], True)
        elif P not in best:
            best[P] = (r['eta'], False)
    return best

def point(eta_f, eta_c, conv, slab):
    if eta_f is None or eta_c is None or not conv:
        return 'UNRESOLVED', None
    E = abs(eta_f - eta_c)
    tol = max(2e-4, 2 * E)
    if 2 * E > 0.02 * slab:
        return 'UNRESOLVED', eta_f - slab
    return ('<=' if eta_f <= slab + tol else 'EXCEEDS'), eta_f - slab

rowsB = {}
NAMEB = {'disc': 'disc', 'square': 'square', 'triangle': 'tri', 'ellipse2': 'ell2', 'ellipse4': 'ell4', 'hexagon': 'hex'}
if csvB and os.path.exists(csvB):
    for r in csv.DictReader(open(csvB)):
        rowsB[(NAMEB.get(r['shape'], r['shape']), r['law'], round(float(r['Phi']), 6))] = r

out = {'cells': {}, 'points': []}
for s in SHAPES:
    for L in LAWS:
        # finest two levels available for this cell (PREDICTION Sec. 2: finest mesh and the next coarser)
        if os.path.exists(os.path.join(odA, f'{s}_{L}_0.01.jsonl')):
            fa = loadA(s, L, '0.01'); ca = loadA(s, L, '0.02')
        else:
            fa = loadA(s, L, hf); ca = loadA(s, L, hc)
        stA = []; stB = []
        for P in GRID:
            slab = slabA[L][str(P)]['eta_max']
            ef = fa.get(P, (None, False)); ec = ca.get(P, (None, False))
            a, gapA = point(ef[0], ec[0], ef[1] and ec[1], slab)
            stA.append(a)
            rb = rowsB.get((s, L, round(P, 6)))
            if rb is None:
                b, gapB = 'MISSING', None
            else:
                conv = str(rb['converged']).strip().lower() in ('1', 'true', 'yes')
                b, gapB = point(float(rb['eta_fine']), float(rb['eta_coarse']), conv, float(rb['eta_slab']))
            stB.append(b)
            out['points'].append(dict(shape=s, law=L, Phi=P, A=a, gapA=gapA, etaA=ef[0], etaA_coarse=ec[0], slabA=slab,
                                      B=b, gapB=gapB, etaB=None if rb is None else float(rb['eta_fine']),
                                      slabB=None if rb is None else float(rb['eta_slab'])))
        if all(x == '<=' for x in stA) and all(x == '<=' for x in stB):
            v = 'YES' if L != 'LH10' else 'UNDECIDED (yes on computed branches only)'
        elif any(a == 'EXCEEDS' and b == 'EXCEEDS' for a, b in zip(stA, stB)):
            v = 'NO'
        else:
            v = 'UNDECIDED'
        out['cells'][f'{s}/{L}'] = dict(verdict=v, A=stA, B=stB)
json.dump(out, sys.stdout, indent=1)
