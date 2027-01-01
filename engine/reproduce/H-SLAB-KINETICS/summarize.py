#!/usr/bin/env python3
"""Summarise the verdict file written by judge.py: the 8 x 6 table of cell verdicts, counts, and the largest
shape-minus-slab value over the nondecreasing laws in each code.  Usage: python3 -I summarize.py verdicts.json"""
import sys, json
v = json.load(open(sys.argv[1]))
SHAPES = ['disc', 'square', 'tri', 'ell2', 'ell4', 'hex']
LAWS = ['P2', 'P05', 'Z', 'MM1', 'MM10', 'MMm05', 'LH1', 'LH10']
print('law     ' + ' '.join('%-9s' % s for s in SHAPES))
count = {}
for L in LAWS:
    row = []
    for s in SHAPES:
        c = v['cells'][s + '/' + L]['verdict']
        count[c] = count.get(c, 0) + 1
        row.append('%-9s' % c.split(' ')[0])
    print('%-7s ' % L + ' '.join(row))
print('counts', json.dumps(count, sort_keys=True))
mono = [p for p in v['points'] if p['law'] != 'LH10']
for code in 'AB':
    gaps = [p['gap' + code] for p in mono if p['gap' + code] is not None]
    print('code %s: largest shape-minus-slab over %d nondecreasing-law points = %.3g' % (code, len(gaps), max(gaps)))
unres = [(p['shape'], p['law'], p['Phi'], code) for p in v['points'] for code in 'AB' if p[code] == 'UNRESOLVED']
print('UNRESOLVED points:', unres)
exc = sorted(set((p['law'], p['Phi']) for p in v['points'] if p['A'] == 'EXCEEDS' and p['B'] == 'EXCEEDS'))
print('EXCEEDS in both codes (law, Phi):', exc)
