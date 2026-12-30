"""Judge of the H-RING-ONE well round 74 long-ring grid (three-way). Usage: judge74.py OUTDIR (fetched *.out files)
Reads the JSON line of each unit, combines codes A and B per point (PREDICTION_R74.md Sec. 3), writes PRED/UNDECIDED lines."""
import sys, os, json
HERE = __file__.rsplit('/', 1)[0]; sys.path.insert(0, HERE)
from rgrid import configs
D = sys.argv[1]
def load(u):
    p = os.path.join(D, u + '.out')
    if not os.path.exists(p): return None
    for line in open(p):
        if line.startswith('{'): return json.loads(line)
    return None
aH = {}
for line in open(os.path.join(HERE, 'out', 'aH.json')):
    if line.strip(): r = json.loads(line); aH[r['name']] = r
cnt = dict(YES=0, NO=0, UND=0, OUT=0); und_units = 0; rows = []; maxmu = 0.0; maxmu_und = 0; high = 0
folds = 0; mcross = 0; cont_und = 0
for c in configs():
    n = c['name']
    for k in ('1.1', '3', '20'):
        kt = k.replace('.', 'p'); A = load('A_%s_k%s' % (n, kt)); B = load('B_%s_k%s' % (n, kt))
        va = A['verdict'] if A else 'MISSING'; vb = B['verdict'] if B else 'MISSING'
        pa = [x['period'] for x in A['cycles'] if x['level'] == 1] if A else []
        pb = [x['period'] for x in B['run_h2']['cycles'] if x['level'] == 1] if B else []
        if A: high += sum(1 for x in A['cycles'] if x['level'] >= 3)
        if va == 'OUT_OF_SCOPE' and vb == 'OUT_OF_SCOPE': v = 'OUT'
        elif va == 'YES' and vb == 'YES' and len(pa) == 1 and len(pb) == 1 and abs(pa[0] - pb[0]) < 1e-6 * pa[0]: v = 'YES'
        elif va == 'NO_CANDIDATE' and vb == 'NO_CANDIDATE': v = 'NO'
        else: v = 'UND'
        cnt[v] += 1
        if v == 'YES' and float(k) >= 3:
            ma = max(x['mults'][0] for x in A['cycles'] if x['level'] == 1); mb = B['mults'][0]; maxmu = max(maxmu, ma, mb)
        if v == 'UND' and float(k) >= 3: maxmu_und += 1
        rows.append('%-9s k=%-4s A=%-12s B=%-12s point=%s periodA=%s periodB=%s' % (n, k, va, vb, v,
                    '%.10g' % pa[0] if pa else '-', '%.10g' % pb[0] if pb else '-'))
    C = load('C_%s' % n)
    if C is None or C.get('stop') != 'end reached': cont_und += 1
    else: folds += len(C['folds']); mcross += len(C['mult_cross'])
    rows.append('%-9s continuation: %s' % (n, 'MISSING' if C is None else 'folds=%s mcross=%s stop=%s steps=%s' % (
        C.get('folds'), C.get('mult_cross'), C.get('stop', C.get('error')), C.get('steps'))))
print('\n'.join(rows))
nh = sum(1 for c in configs() if aH[c['name']]['hopfs'])
l1neg = sum(1 for c in configs() if aH[c['name']]['hopfs'] and aH[c['name']]['hopfs'][0]['l1'] < 0)
print('counts: YES %d, NO-candidate %d, UNDECIDED %d, OUT OF SCOPE %d; level>=3 cycles found (code A): %d' % (cnt['YES'], cnt['NO'], cnt['UND'], cnt['OUT'], high))
print('PRED L1 = %s (%d of 22 configs with a Hopf gain)' % ('held' if nh == 22 else 'failed', nh)); print('UNDECIDED L1 = 0')
print('PRED L2 = YES %d NO %d UND %d OUT %d' % (cnt['YES'], cnt['NO'], cnt['UND'], cnt['OUT'])); print('UNDECIDED L2 = %d' % cnt['UND'])
print('PRED L3 = %s (%d of 22 with l1 < 0)' % ('held' if l1neg == 22 else 'failed', l1neg)); print('UNDECIDED L3 = 0')
print('PRED L4 = folds %d mcross %d' % (folds, mcross)); print('UNDECIDED L4 = %d' % cont_und)
print('PRED L5 = max nontrivial |mu| at kappa>=3 YES points %.4f' % maxmu); print('UNDECIDED L5 = %d' % maxmu_und)
print('UNDECIDED total = %d' % (cnt['UND'] + cont_und))
