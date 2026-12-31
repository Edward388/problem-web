#!/usr/bin/env python3
"""H-FREE-BRACKETS step 3, code B: abstract structure constants only (no matrices), reuses fb_codeB.run / Span.
sl_n from the E_ij / H_i formulas (fb_codeB.sc_sln), sl2 = <h,e,f> (fb_codeB.sc_sl2), so_n from the formula
[M_ij, M_kl] = d_jk M_il - d_ik M_jl - d_jl M_ik + d_il M_jk on the basis M_ij (i < j), M_ba = -M_ab, M_aa = 0.
Unit syntax as in fb3_codeA.py. Usage: python3 -I fb3_codeB.py <unit> [...]"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fb_codeB as B

def parse(unit):
    out = []
    for part in unit.split('+'):
        if 'x' in part: s, m = part.split('x'); out += [s] * int(m)
        else: out.append(part)
    return out

def sc_so(n, off=0):
    idx = {}; t = 0
    for i in range(n):
        for j in range(i+1, n): idx[(i, j)] = off + t; t += 1
    def M(a, b):  # returns (index, sign) or None
        if a == b: return None
        return (idx[(a, b)], 1) if a < b else (idx[(b, a)], -1)
    out = []
    for (i, j), a in idx.items():
        for (k, l), b in idx.items():
            terms = {}
            for (d, (r, s), c) in (((j == k), (i, l), 1), ((i == k), (j, l), -1), ((j == l), (i, k), -1), ((i == l), (j, k), 1)):
                if d:
                    m = M(r, s)
                    if m: terms[m[0]] = terms.get(m[0], 0) + c * m[1]
            for kk, c in terms.items():
                if c: out.append((a, b, kk, c))
    return t, out

def algebra(unit, p, seed):
    out = []; off = 0
    for k in parse(unit):
        if k == 'sl2': d, s = B.sc_sl2(off)
        elif k.startswith('sl'): d, s = B.sc_sln(int(k[2:]), off)
        elif k.startswith('so'): d, s = sc_so(int(k[2:]), off)
        else: raise SystemExit('unknown summand ' + k)
        out += s; off += d
    return off, out

B.algebra = algebra
if __name__ == '__main__':
    for unit in sys.argv[1:]:
        for seed in (1, 2):
            for p in (2147483647, 2147483629):
                B.run(unit, seed, p)
