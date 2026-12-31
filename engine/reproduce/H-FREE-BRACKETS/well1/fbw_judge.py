#!/usr/bin/env python3
"""Judge for the H-FREE-BRACKETS well step 1. Decision rule: PREDICTION_WELL1.md.
  fbw_judge.py unit CKFILE UNIT "CODES"   -> per-unit result (run inside the batch job)
  fbw_judge.py all OUTDIR                 -> table and three-way counts over every <unit>.out in OUTDIR (Mac, after fetch)
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fbw_common as C

def parse(line):
    t = line.split(); d = {'code': t[1], 'alg': t[2]}
    for f in t[3:]:
        if '=' in f: k, v = f.split('=', 1); d[k] = v
    d['g'] = int(d['g']); d['dim'] = int(d['dim'])
    d['dims'] = [int(x) for x in d['dims'].split(',')]
    return d

def judge(runs, unit, codes):
    out = []
    if not runs:
        return ['UNIT %s runs=0' % unit, 'PRED %s = UNDECIDED' % unit, 'UNDECIDED %s = 1' % unit], 'UNDECIDED', None
    alg, g, dim = runs[0]['alg'], runs[0]['g'], runs[0]['dim']
    assert all(r['alg'] == alg and r['g'] == g and r['dim'] == dim for r in runs)
    W = C.witt_cum(dim, g); Lmax = len(W)
    low = [max((r['dims'][L] if L < len(r['dims']) else r['dims'][-1]) for r in runs) for L in range(Lmax)]
    expected = 4 * len(codes.split())
    byc = {}
    for r in runs: byc.setdefault(r['code'], set()).add(tuple(r['dims']))
    agree = len(set().union(*byc.values())) == 1
    if len(runs) < expected: v = 'UNDECIDED'
    elif low == W: v = 'YES'
    else: v = 'UNDECIDED'
    out.append('UNIT %s alg=%s g=%d dim=%d runs=%d of %d codes=%s all_runs_equal=%s' % (unit, alg, g, dim, len(runs), expected, ''.join(sorted(byc)), agree))
    out.append('W %s = %s' % (unit, ','.join(map(str, W))))
    out.append('LOWER %s = %s' % (unit, ','.join(map(str, low))))
    if v != 'YES' and len(runs) == expected:
        out.append('DEFICIT %s at L = %s' % (unit, ','.join(str(L + 1) for L in range(Lmax) if low[L] < W[L])))
    out.append('PRED %s = %s' % (unit, v)); out.append('UNDECIDED %s = %d' % (unit, v != 'YES'))
    return out, v, (alg, g, dim, W, agree)

def main():
    if sys.argv[1] == 'unit':
        ck, unit, codes = sys.argv[2], sys.argv[3], sys.argv[4]
        runs = [parse(l) for l in open(ck) if l.startswith('RUN ')]
        print('\n'.join(judge(runs, unit, codes)[0]))
        return
    od = sys.argv[2]; cnt = {}; rows = []; disagree = []
    files = sorted(f for f in os.listdir(od) if f.endswith('.out'))
    for f in files:
        unit = f[:-4]
        lines = open(os.path.join(od, f)).read().splitlines()
        runs = [parse(l) for l in lines if l.startswith('RUN ')]
        codes = 'A' if unit.startswith(('E6gap', 'E7gap')) else 'A B'
        res, v, info = judge(runs, unit, codes)
        gate = 'ALL DONE' in lines
        if not gate: v = 'UNDECIDED'
        g = info[1] if info else '?'
        cnt.setdefault(g, {'YES': 0, 'NO': 0, 'UNDECIDED': 0})[v] += 1
        if info and not info[4]: disagree.append(unit)
        rows.append('%-12s g=%s dim=%-5s %-9s gate=%s values=%s' % (unit, g, info[2] if info else '?', v, gate, ','.join(map(str, info[3])) if info else '-'))
        print('PRED %s = %s' % (unit, v))
    print('\n'.join(rows))
    tot = {'YES': 0, 'NO': 0, 'UNDECIDED': 0}
    for g in sorted(cnt, key=str):
        c = cnt[g]; print('COUNT g=%s yes %d / no %d / undecided %d' % (g, c['YES'], c['NO'], c['UNDECIDED']))
        for k in tot: tot[k] += c[k]
    print('COUNT total yes %d / no %d / undecided %d (units %d)' % (tot['YES'], tot['NO'], tot['UNDECIDED'], len(files)))
    print('UNITS where some run fell below the maximum (seed/prime/code disagreement): %s' % (', '.join(disagree) or 'none'))
    print('PRED ALL = yes=%d,no=%d,undecided=%d' % (tot['YES'], tot['NO'], tot['UNDECIDED']))
    print('UNDECIDED total = %d' % tot['UNDECIDED'])

if __name__ == '__main__':
    main()
