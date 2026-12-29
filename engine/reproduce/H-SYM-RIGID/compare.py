#!/usr/bin/env python3
"""Compare code A and code B outputs; three-way counts (yes / no / undecided) per unit (n,k,seed,s).
Planned units listed explicitly; any planned unit missing from either code is undecided."""
import json, glob, math, sys, os
here = os.path.dirname(os.path.abspath(__file__))
A = {}; B = {}
for f in glob.glob(os.path.join(here, 'out', 'A*.jsonl')):
    for l in open(f):
        r = json.loads(l); A[(r['n'], r['k'], r['seed'], r['s'])] = r
for f in glob.glob(os.path.join(here, 'out', 'B*.jsonl')):
    for l in open(f):
        r = json.loads(l); B[(r['n'], r['k'], r['seed'], r['s'])] = r
planned = [(n, 2, sd, s) for n in range(5, 17) for sd in (1, 2, 3) for s in range(2)] + \
          [(n, 3, sd, s) for n in range(7, 11) for sd in (1, 2, 3) for s in range(3)]
added = [(n, 2, sd, s) for n in (17, 18, 20, 22, 24, 26, 28, 30) for sd in (1, 2, 3) for s in range(2)] + \
        [(n, 3, sd, s) for n in (11, 12, 13, 14) for sd in (1, 2, 3) for s in range(3)] + \
        [(n, 4, 1, s) for n in (8, 9, 10, 11) for s in range(4)]
def verdict(u):
    a, b = A.get(u), B.get(u)
    if a is None or b is None: return 'undecided'
    if (a['rank'], a['changes']) != (b['rank'], b['changes']): return 'undecided'
    if a['pred_rank'] != b['pred_rank'] or a['pred_changes'] != b['pred_changes']: return 'undecided'
    return 'yes' if (a['rank'] == a['pred_rank'] and a['changes'] == a['pred_changes']) else 'no'
for name, U in (('planned', planned), ('added after prediction', added)):
    cnt = {'yes': 0, 'no': 0, 'undecided': 0}; und = []
    for u in U:
        v = verdict(u); cnt[v] += 1
        if v != 'yes': und.append((u, v))
    print(name, len(U), cnt, 'non-yes:', und)
print('best per (n,k), seed 1: s, N, rank, changes, eps=rank/N, delta=log(changes)/log(N)-1, changes/row')
for (n, k, sd, s), a in sorted(A.items()):
    if sd != 1 or verdict((n, k, sd, s)) != 'yes': continue
    N = a['N']; print(n, k, s, N, a['rank'], a['changes'], round(a['rank']/N, 4), round(math.log(a['changes'])/math.log(N)-1, 4), a['changes']//N)
