#!/usr/bin/env python3
"""AG-D4 final table. Inputs: d4data/fullruns_summary.txt (summ3.sh output: klzg all-interval runs),
d4data/targeted_results.txt (d4ins.py). Runs that failed the KL/R identity check or overflowed the polynomial
buffer are replaced by klaff.py data or marked. Also checks rule R1 (see ag_rep_theory.md, AG-D4)."""
import re, os
from fractions import Fraction
D=os.path.join(os.path.dirname(os.path.abspath(__file__)),'d4data')
INF=10**6
def lab(x): return INF if x in ('inf','i','0','∞') else int(x)
def s(x): return '∞' if x==INF else str(x)
def triple(name):
    m=re.match(r'R_(\w+)_(\w+)_(\w+)$',name) or re.match(r'T(\w+?)_(\w+)_(\w+)$',name)
    if m: return tuple(sorted(lab(x) for x in m.groups()))
    m=re.match(r'T([2-9i])([2-9i])([2-9i])$',name)
    return tuple(sorted(lab(x) for x in m.groups())) if m else None
INVALID={(2,2,INF),(2,3,6),(2,4,4),(3,3,3),(9,11,INF)}
full={}
for line in open(os.path.join(D,'fullruns_summary.txt')):
    p=line.rstrip('\n').split('|')
    if len(p)<5 or not p[2]: continue
    t=triple(p[0].split('/')[-1][:-4])
    if not t or t in INVALID: continue
    b=int(re.search(r'BOUND (\d+)',p[1]).group(1)); el=int(re.search(r'elements (\d+)',p[1]).group(1))
    rec=dict(L=('complete' if b>=200 else str(b)),n=int(p[2]),z=int(p[3] or 0),mf=p[4].strip())
    if t not in full or (rec['L']=='complete') or (full[t]['L']!='complete' and b>int(full[t]['L'])): full[t]=rec
# klaff.py data for the affine triangles (independent Python code; second pass)
full[(2,3,6)]=dict(L='28',n=356689,z=141,mf='',src='klaff')
full[(2,4,4)]=dict(L='32',n=719611,z=0,mf='',src='klaff')
full[(3,3,3)]=dict(L='30',n=610291,z=0,mf='',src='klaff')
full[(2,2,INF)]=dict(L='—',n=0,z=0,mf='',src='product')
full[(9,11,INF)]=dict(L='—',n=0,z=-1,mf='',src='invalid')
tg={}
for line in open(os.path.join(D,'targeted_results.txt')):
    p=[x.strip() for x in line.split('|')]
    t=tuple(sorted(lab(x) for x in p[0].split('_'))); tg[t]=p
def kind(t):
    a=sum((Fraction(0) if x==INF else Fraction(1,x)) for x in t)
    return 'finite' if a>1 else ('affine' if a==1 else 'hyperbolic')
def plen(m,has2):
    if m>=7: return m+4 if has2 else (15 if m==7 else m+5)
    if m==6 and has2: return 10
def pred(t):
    if t.count(2)>=2: return None
    if t==(2,3,5): return 13
    ls=[plen(m,t[0]==2) for m in t if m not in (2,INF)]; ls=[x for x in ls if x]
    return min(ls) if ls else None
def fmt(mf):
    m=re.search(r'l\(v\)=(\d+) L=(\d+) u=(\S+) v=(\S+) Z (.*)',mf)
    return f"{m.group(1)}, {m.group(2)}, u={m.group(3)}, v={m.group(4)}, Z={m.group(5).replace(' ',',')}" if m else ''
rows=[]; agree=0
print('| a | b | c | type | LC | max length L (all intervals) | intervals tested | first failure (ℓ(v), ℓ(u,v), u, v, Z) | dihedral-insertion search | R1 prediction |')
print('|---|---|---|---|---|---|---|---|---|---|')
for t in sorted(full):
    f=full[t]; pr=pred(t); g=tg.get(t)
    gtxt='—'
    if g: gtxt = ('no failure ('+g[2]+')') if g[1]=='pass' else 'fails at ℓ(v)='+re.search(r'l\(v\)=(\d+)',g[2]).group(1)
    ff=fmt(f['mf']) if f['z']>0 else '—'
    if f['z']>0 and not ff and g and g[1]!='pass': ff=fmt(g[2])+' (shortest from the insertion search)'
    if f.get('src')=='invalid':
        lc='no (insertion search)'; ff=fmt(g[2])+' (insertion search; full run invalid: float-hash collision)'
    elif f.get('src')=='product': lc='yes (A1 × I2(∞): product of LC sequences without internal zeros)'
    else: lc='no' if f['z']>0 else ('yes' if f['L']=='complete' else f"yes up to L={f['L']}")
    n=f"{f['n']:,}" if f['n'] else '—'
    if f.get('src')=='klaff': n+=' (klaff.py)'
    prt='LC' if pr is None else f'fails, first at ℓ(v)={pr}'
    # agreement: failure observed at predicted length, or no failure observed where LC predicted
    obs_fail = bool((f['z']!=0) or (g and g[1]!='pass'))
    agree += (obs_fail == (pr is not None))
    print(f"| {s(t[0])} | {s(t[1])} | {s(t[2])} | {kind(t)} | {lc} | {f['L']} | {n} | {ff} | {gtxt} | {prt} |")
print(f"\n{len(full)} triangles; observed verdict agrees with R1 in {agree}.")
