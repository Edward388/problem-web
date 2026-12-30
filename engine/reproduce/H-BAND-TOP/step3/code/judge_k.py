# judge_k.py OUTDIR UNITS_MAIN -- three-way judge of H-BAND-TOP' step 3 cluster recheck (rule: step3/PREDICTION_K.md). Missing/failed unit = undecided.
import json, sys, os, collections
D, U = sys.argv[1], sys.argv[2]
units = [l.split('\t')[0] for l in open(U) if l.strip()]
rec = {}
for u in units:
    f = os.path.join(D, u + '.out')
    if not os.path.exists(f): continue
    txt = open(f).read()
    if 'ALL DONE' not in txt: continue
    js = [l for l in txt.splitlines() if l.startswith('{')]
    if len(js) == 1:
        r = json.loads(js[0])
        # validity filter, PREDICTION_K.md Sec. 4 (added after the smoke, before main results)
        if r.get('part') == 'K1' and (r['symerr'] > 1e-6 or r['lam1min'] < -1e-3*r['bw']): print('INVALID_RUN', u, 'symerr %.3g lam1min %.3g bw %.3g' % (r['symerr'], r['lam1min'], r['bw'])); continue
        if r.get('part') == 'K2' and r['sym_keep'] > 1e-6: print('INVALID_RUN', u, 'sym_keep %.3g' % r['sym_keep']); continue
        rec[u] = r
print('UNITS planned %d, finished with ALL DONE %d, missing %d' % (len(units), len(rec), len(units) - len(rec)))
for u in units:
    if u not in rec: print('MISSING_UNIT', u)
und = 0
# ---- K1
grp = ['p4', 'p4', 'p6', 'p6', 'p6']; Bs = {'p4': (120, 160), 'p6': (108, 144)}; Bm = {'p4': (40, 80), 'p6': (36, 72)}
K1 = collections.Counter(); locs = [0, 0]; nm11 = None; bconv = [0, 0]
for i in range(5):
    g = grp[i]; keys = ['K1_u%d_A16' % i, 'K1_u%d_A20' % i, 'K1_u%d_B%d' % (i, Bs[g][0]), 'K1_u%d_B%d' % (i, Bs[g][1])]
    for k in keys[2:] + ['K1s_u%d_B%d' % (i, n) for n in Bm[g]]:
        bconv[1] += 1; bconv[0] += k in rec
    R = [rec.get(k) for k in keys]
    if any(r is None for r in R): v = 'undecided'
    else:
        p = [r['verdict'] == 'no' for r in R]
        if all(p): v = 'undecided' if (R[1]['margin'] < 0.5*R[0]['margin'] or R[3]['margin'] < 0.5*R[2]['margin']) else 'no'
        elif any(p): v = 'undecided'
        else: v = 'yes'
    flagA = None
    if R[0] and R[1]: flagA = abs(R[1]['gmax'] - R[0]['gmax'])/abs(R[1]['gmax']) > 0.1
    src = (R[0] or R[1] or R[2] or R[3] or {}).get('src', '?')
    if v == 'yes':
        for r in R:
            k = r['kstar']; atMK = (abs(k[0]-3.14159265) < 1e-3 and abs(k[1]-3.14159265) < 1e-3) if g == 'p4' else (abs(k[0]-2.0943951) < 1e-3 and abs(k[1]-3.6275987) < 1e-3)
            locs[1] += 1; locs[0] += atMK
    K1[v] += 1; und += v == 'undecided'
    if src == 'nm_all.jsonl:11': nm11 = '%s%s' % (v, ' A-not-converged' if flagA else '')
    print('K1', i, src, g, v, 'A_not_converged=%s' % flagA, ' | '.join('%s %s m=%.3g d=%.3g gap=%.3g gmax=%.6g k=(%.4f,%.4f)' % (k, r['verdict'], r['margin'], r['dist_over_b'], r['gap_over_bw'], r['gmax'], *r['kstar']) if r else '%s MISSING' % k for k, r in zip(keys, R)))
for i in range(5):
    for n in Bm[grp[i]]:
        r = rec.get('K1s_u%d_B%d' % (i, n))
        print('K1-suppl', i, n, ('%s m=%.3g gmax=%.6g k=(%.4f,%.4f)' % (r['verdict'], r['margin'], r['gmax'], *r['kstar'])) if r else 'MISSING')
# ---- K2
cfgs = [('base', '0')] + [(f, e) for f in ('CMM', 'PMM', 'P2') for e in ('1e-3', '3e-3', '1e-2', '3e-2', '1e-1')]
runs = [('A', 12), ('A', 16), ('B', 80), ('B', 120)]
cls = {}; agree = [0, 0]
def three(vals):
    if any(v is None for v in vals): return 'undecided'
    return 'off' if all(vals) else ('on' if not any(vals) else 'undecided')
for f, e in cfgs:
    R = [rec.get('K2_%s_%s_%s%d' % (f, e, c, r)) for c, r in runs]
    o4 = three([r['off4'] if r else None for r in R]); oH = three([r['offH'] if r else None for r in R])
    aM = three([(r['dM_over_b'] > 1e-3) if r else None for r in R]).replace('off', 'leftM').replace('on', 'atM')
    cls[(f, e)] = (o4, oH, aM); und += (o4 == 'undecided') + (oH == 'undecided')
    if all(R):
        ca = [(r['offH'], r['dM_over_b'] > 1e-3) for r in R[:2]]; cb = [(r['offH'], r['dM_over_b'] > 1e-3) for r in R[2:]]
        agree[1] += 1; agree[0] += (len(set(ca)) == 1 and len(set(cb)) == 1 and ca[0] == cb[0])
    print('K2', f, e, 'S_G(p4mm):', o4, 'S_G(H):', oH, 'M:', aM, ' | '.join('%s%d m4=%.3g mH=%.3g dM=%.3g d4=%.3g dH=%.3g gap=%.3g k=(%.4f,%.4f) keep=%.1e brk=%.1e' % (c, rr, r['margin4'], r['marginH'], r['dM_over_b'], r['d4_over_b'], r['dH_over_b'], r['gap_over_bw'], *r['kstar'], r['sym_keep'], r['sym_brk']) if r else '%s%d MISSING' % (c, rr) for (c, rr), r in zip(runs, R)))
def fam(f): return [cls[(f, e)] for e in ('1e-3', '3e-3', '1e-2', '3e-2', '1e-1')]
b = cls[('base', '0')]
print('PRED K1a = no %d (yes %d, undecided %d)' % (K1['no'], K1['yes'], K1['undecided']))
print('PRED K1b = code-B runs finished %d of %d' % tuple(bconv))
print('PRED K1c = yes %d; nm_all:11 %s' % (K1['yes'], nm11))
print('PRED K1d = maximiser at M/K in %d of %d runs of yes media' % tuple(locs))
print('PRED SB1 = base %s %s %s' % b)
for nm, f in (('SB2', 'CMM'), ('SB3', 'PMM'), ('SB4', 'P2')):
    L = fam(f); eps = ('1e-3', '3e-3', '1e-2', '3e-2', '1e-1')
    onH = sum(x[1] == 'on' for x in L); offH = [e for e, x in zip(eps, L) if x[1] == 'off']; left = [e for e, x in zip(eps, L) if x[2] == 'leftM']
    print('PRED %s = %s on S_G(H) %d of 5; off S_G(H) at %s; off S_G(p4mm) at %s; left M at %s' % (nm, f, onH, offH or 'none', [e for e, x in zip(eps, L) if x[0] == 'off'] or 'none', left or 'none'))
print('PRED SB5 = codes agree in %d of %d complete configurations' % tuple(agree))
print('UNDECIDED total = %d' % und)
