#!/usr/bin/env python3
"""judge_r59b.py - three-way judgment (chaotic / regular / undecided) of the orbits in run_out_b.txt.
The classifier, thresholds and predictions were committed before the main runs. Usage: python3 -I judge_r59b.py run_out_b.txt"""
import sys, math, collections
TH_CHAOS = 0.02; R_REG = 0.65; DH, DL = 1e-6, 1e-8
def cls(d):
    if d['status'] != 'OK' or not all(map(math.isfinite, (d['l4'], d['l2'], d['l']))): return 'undecided'
    if d['dH'] > DH or d['dL'] > DL: return 'undecided'
    r1 = d['l'] / d['l2'] if d['l2'] > 0 else float('nan')
    r2 = d['l2'] / d['l4'] if d['l4'] > 0 else float('nan')
    if d['l'] >= TH_CHAOS and r1 >= 0.8: return 'chaotic'
    if r1 <= R_REG and r2 <= R_REG: return 'regular'
    return 'undecided'
groups = collections.OrderedDict(); expected = collections.Counter(); stopped = []
for line in open(sys.argv[1]):
    if line.startswith('CHUNK_STOPPED'): stopped.append(line.strip()); continue
    if line.startswith('CHUNK '):
        t = line.split(); expected[(t[1], int(t[2]), float(t[3]))] += int(t[5]); continue
    if not line.startswith('ORBIT'): continue
    t = line.split(); kv = dict(x.split('=') for x in t[6:12])
    d = dict(surf=t[1], N=int(t[2]), level=float(t[3]), rho=float(kv['rho']), l4=float(kv['lamT4']), l2=float(kv['lamT2']),
             l=float(kv['lamT']), dH=float(kv['dH']), dL=float(kv['dL']), status=t[12])
    groups.setdefault((d['surf'], d['N'], d['level']), []).append((d, cls(d)))
print('group (surface, N, alpha_deg; -1 = generic) | orbits | chaotic | regular | undecided | median rho | median lam(T) | max lam(T) among regular | min lam(T) among chaotic')
C = {}
for k in expected: groups.setdefault(k, [])
for k, v in groups.items():
    c = collections.Counter(x[1] for x in v); miss = max(0, expected[k] - len(v)); c['undecided'] += miss; C[k] = c
    if miss: print('MISSING ORBITS (counted undecided):', k, miss)
    if not v: print(k, '| no orbit finished'); continue
    rhos = sorted(x[0]['rho'] for x in v); lams = sorted(x[0]['l'] for x in v if math.isfinite(x[0]['l']))
    regmax = max([x[0]['l'] for x in v if x[1] == 'regular'] or [float('nan')])
    chmin = min([x[0]['l'] for x in v if x[1] == 'chaotic'] or [float('nan')])
    print(k, '|', len(v), '|', c['chaotic'], '|', c['regular'], '|', c['undecided'], '|', '%.4g' % rhos[len(rhos)//2], '|', '%.4g' % lams[len(lams)//2], '|', '%.4g' % regmax, '|', '%.4g' % chmin)
def get(s, n, a): return C.get((s, n, float(a)), collections.Counter())
def verdict(name, ok, cnt):
    if sum(cnt.values()) == 0: print('MISSING:', name); return
    print('PRED', name, '=', 'HELD' if ok else 'FAILED', dict(cnt))
k1, k2, k3 = get('s2',4,-1), get('s2',3,-1), get('rp2',4,0)
verdict('K1 s2 N=4 generic >= 1 chaotic (known chaos)', k1['chaotic'] >= 1, k1)
verdict('K2 s2 N=3 generic 0 chaotic (known integrable)', k2['chaotic'] == 0, k2)
verdict('K3 rp2 N=4 L=0 0 chaotic (known integrable)', k3['chaotic'] == 0, k3)
for nm, a in (('Q1', 0.5), ('Q2', 1), ('Q3', 2), ('Q4', 5)):
    c = get('rp2',4,a); verdict('%s rp2 N=4 alpha=%g >= 1 chaotic' % (nm, a), c['chaotic'] >= 1, c)
z = get('s2z',4,-1); verdict('Z s2 N=4 zero total circulation, generic L: >= 1 chaotic', z['chaotic'] >= 1, z)
und = sum(c['undecided'] for c in C.values()); print('UNDECIDED total:', und)
for s in stopped: print(s)
