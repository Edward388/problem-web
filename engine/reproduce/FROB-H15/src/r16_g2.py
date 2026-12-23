#!/usr/bin/env python3
"""Round 16, task 3 (the engine's notes, sec. 16.0): genus-2 staircase S16 over Q, classes D0 (CM), D1 (J ~ E^2), D2a (J ~ E1 x E2), D2b (RM, LMFDB), D3 (End = Z, LMFDB).
  gen OUT.json                       build the curve list (seed 16)
  run CURVES.json i0 i1 X CKPT BIN   p-rank-0 primes by the C program BIN for p <= X; validation: Python hw (frob_q.py) for p <= 400,
                                     elliptic point counts for D1/D2a for p <= 3000; one JSON line per curve in CKPT (resume), RES lines, ALL DONE."""
import sys, os, json, random, subprocess, time
import numpy as np
from m1_ss import model, primes_upto, good
CMJ = {0, 1728, -3375, 8000, -32768, 54000, 287496, -884736, -12288000, 16581375, -884736000, -147197952000, -262537412640768000}
def jinv(a2, a4, a6):  # y^2 = x^3 + a2 x^2 + a4 x + a6
    b2, b4, b6 = 4 * a2, 2 * a4, 4 * a6; b8 = b2 * a6 - a4 * a4  # a1 = a3 = 0: b8 = a2 a6 *4 /4 ... use standard: b8 = 4 a2 a6 - a4^2
    b8 = 4 * a2 * a6 - a4 * a4
    c4 = b2 * b2 - 24 * b4; disc = -b2 * b2 * b8 - 8 * b4 ** 3 - 27 * b6 * b6 + 9 * b2 * b4 * b6
    return (None if disc == 0 else (c4 ** 3, disc))
def cubic_ap(c3, c2, c1, c0, p):
    x = np.arange(p, dtype=np.int64); v = (((c3 * x + c2) % p * x + c1) % p * x + c0) % p
    sq = np.zeros(p, dtype=bool); sq[(np.arange(1, p, dtype=np.int64) ** 2) % p] = True
    return -int(np.where(v == 0, 0, np.where(sq[v], 1, -1)).sum())
def is_cm(c3, c2, c1, c0):
    # monic-ize: y^2 = c3 x^3 + ... ; substitute x = X / c3, y = Y / c3: Y^2 = X^3 + c2 X^2 + c1 c3 X + c0 c3^2
    j = jinv(c2, c1 * c3, c0 * c3 * c3)
    if j is None: return None
    num, den = j
    return any(num == cm * den for cm in CMJ)
def gen(out):
    R = random.Random(16); C = []
    for c in (1, 2, 3, 5, 6, 7): C.append({'cls': 'D0', 'kind': 'x5+c', 'F': [c, 0, 0, 0, 0, 1], 'bad': 10 * c})
    for c in (1, 2, 3, 5): C.append({'cls': 'D0', 'kind': 'x5+cx', 'F': [0, c, 0, 0, 0, 1], 'bad': 10 * c})
    seen = set()
    while sum(1 for x in C if x['cls'] == 'D1') < 20:
        a = R.randint(-30, 30)
        if a in seen: continue
        seen.add(a)
        if is_cm(1, a, a, 1) in (None, True): continue
        F = [1, 0, a, 0, a, 0, 1]
        if any(not good(F, p) for p in []): continue
        C.append({'cls': 'D1', 'kind': 'g(x^2) palindromic', 'F': F, 'bad': 0, 'E1': [1, a, a, 1], 'E2': [1, a, a, 1]})
    while sum(1 for x in C if x['cls'] == 'D2a') < 20:
        a, b, c = R.randint(-20, 20), R.randint(-20, 20), R.randint(-20, 20)
        if c == 0: continue
        if is_cm(1, a, b, c) in (None, True) or is_cm(c, b, a, 1) in (None, True): continue
        cert = None
        for p in primes_upto(200):
            if p < 7 or c % p == 0: continue
            x1, x2 = cubic_ap(1, a, b, c, p), cubic_ap(c, b, a, 1, p)
            if abs(x1) != abs(x2): cert = p; break
        if cert is None: continue
        C.append({'cls': 'D2a', 'kind': 'g(x^2) generic', 'F': [c, 0, b, 0, a, 0, 1], 'bad': 0, 'E1': [1, a, b, c], 'E2': [c, b, a, 1], 'noniso_cert_p': cert})
    ctl = json.load(open(os.environ.get('CONTROL_CURVES', 'control_curves.json')))['data']
    for cv in ctl:
        if cv['type'] == 'RM': C.append({'cls': 'D2b', 'kind': 'LMFDB RM', 'label': cv['label'], 'F': model(json.loads(cv['eqn'])), 'bad': cv['cond']})
    m1 = json.load(open(os.environ.get('M1_CURVES', 'm1_curves.json')))['data']; seenc = set(); n3 = 0
    for cv in m1:
        k = cv['label'].rsplit('.', 2)[0]
        if k in seenc: continue
        seenc.add(k); C.append({'cls': 'D3', 'kind': 'LMFDB End=Z', 'label': cv['label'], 'F': model(json.loads(cv['eqn'])), 'bad': cv['cond']}); n3 += 1
        if n3 == 40: break
    for i, c in enumerate(C): c['id'] = i
    json.dump(C, open(out, 'w'), indent=0)
    from collections import Counter; print(Counter(c['cls'] for c in C), len(C))
def run_curve(c, X, BIN):
    F = c['F']; t0 = time.time()
    out = subprocess.run([BIN, '7', str(X), str(c['bad'])] + [str(x) for x in F], capture_output=True, text=True, check=True).stdout.split('\n')
    pr0 = [int(l.split()[1]) for l in out if l.startswith('PR0')]; skip = [int(l.split()[1]) for l in out if l.startswith('SKIP')]
    dn = [l for l in out if l.startswith('DONE')][0].split(); ngood, nno = int(dn[1]), int(dn[2])
    sec = time.time() - t0
    # validation 1: Python hw for good p <= 400
    from frob_q import hw
    mm = []; nv = 0; s0 = set(pr0)
    for p in primes_upto(min(400, X)):
        if p < 7 or p in skip: continue
        nv += 1
        if hw(F, p)[1] != (p in s0): mm.append(p)
    # validation 2: elliptic factors
    me = []; ne = 0
    if 'E1' in c:
        for p in primes_upto(min(3000, X)):
            if p < 7 or p in skip: continue
            e1, e2 = c['E1'], c['E2']
            if e1[3] % p == 0 or e2[0] % p == 0: continue
            ne += 1
            both = cubic_ap(*e1, p) == 0 and cubic_ap(*e2, p) == 0
            if both != (p in s0): me.append(p)
    return {'id': c['id'], 'cls': c['cls'], 'X': X, 'pr0': pr0, 'skip': skip, 'ngood': ngood, 'nnonord': nno, 'hw_checked': nv, 'hw_mismatch': mm,
            'ell_checked': ne, 'ell_mismatch': me, 'sec_c': round(sec, 1)}
def run(path, i0, i1, X, ckpt, BIN):
    C = json.load(open(path)); done = {}
    if os.path.exists(ckpt):
        for line in open(ckpt):
            if line.strip(): o = json.loads(line); done[o['id']] = line.strip()
    f = open(ckpt, 'a')
    for c in C[i0:i1]:
        if c['id'] in done: continue
        line = json.dumps(run_curve(c, X, BIN)); f.write(line + '\n'); f.flush(); os.fsync(f.fileno()); done[c['id']] = line
    f.close()
    for c in C[i0:i1]: print('RES ' + done[c['id']])
    print('ALL DONE', i0, i1)
if __name__ == '__main__':
    if sys.argv[1] == 'gen': gen(sys.argv[2])
    elif sys.argv[1] == 'run': run(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6], sys.argv[7])
