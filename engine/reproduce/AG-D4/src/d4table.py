#!/usr/bin/env python3
"""D4 table: read summ3.sh output (file|BOUND b elements n|tested|Zfail|MINFAIL ...) and print one markdown row per
rank-3 Coxeter triangle (a<=b<=c, inf last), keeping the run with the largest complete length bound."""
import sys, re
from fractions import Fraction
INF=10**6
def lab(x): return INF if x in ('inf','i','0') else int(x)
def triple(name):
    m=re.match(r'R_(\w+)_(\w+)_(\w+)$',name) or re.match(r'T(\w+?)_(\w+)_(\w+)$',name)
    if m: return tuple(sorted(lab(x) for x in m.groups()))
    m=re.match(r'T([2-9i])([2-9i])([2-9i])$',name)
    if m: return tuple(sorted(lab(x) for x in m.groups()))
    return None
best={}
for line in open(sys.argv[1]):
    p=line.rstrip('\n').split('|')
    if len(p)<5 or not p[2]: continue
    t=triple(p[0].split('/')[-1][:-4])
    if not t: continue
    b=int(re.search(r'BOUND (\d+)',p[1]).group(1)); rec=(b,int(p[2]),int(p[3] or 0),p[4],p[0])
    if t not in best or b>best[t][0]: best[t]=rec
def s(x): return '∞' if x==INF else str(x)
def kind(t):
    a=sum((Fraction(0) if x==INF else Fraction(1,x)) for x in t)
    return 'finite' if a>1 else ('affine' if a==1 else 'hyperbolic')
print('| a | b | c | type | LC (up to L) | L | intervals tested | first failure: ℓ(v), L(u,v), u, v, Z |')
print('|---|---|---|---|---|---|---|---|')
for t in sorted(best):
    b,n,z,mf,f=best[t]
    print(f'| {s(t[0])} | {s(t[1])} | {s(t[2])} | {kind(t)} | no | {"complete" if b>=200 else b} | {n:,} | {mf if z else "—"} ({z} fail) |' if z else
          f'| {s(t[0])} | {s(t[1])} | {s(t[2])} | {kind(t)} | yes | {"complete" if b>=200 else b} | {n:,} | — |')
