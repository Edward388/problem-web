#!/usr/bin/env python3
"""For LOCALOK_NOLATTICE / OBSTRUCTED lines: periodic tiling search of index k (all abelian groups of order k|D|, all B)
with btile. Usage: tile_try.py file kmax start count"""
import sys, ast, subprocess, os
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
here=os.path.dirname(os.path.abspath(__file__))
f,KM,ST,CNT=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4])
from itertools import product
def parts(a,mx=None):
    if a==0: yield []; return
    if mx is None: mx=a
    for x in range(min(a,mx),0,-1):
        for r in parts(a-x,x): yield [x]+r
def fac(n):
    f={};q=2
    while q*q<=n:
        while n%q==0: f[q]=f.get(q,0)+1; n//=q
        q+=1
    if n>1: f[n]=f.get(n,0)+1
    return f
def groups(n):
    per=[[ [p**e for e in pa] for pa in parts(a)] for p,a in fac(n).items()]
    for combo in product(*per): yield sorted([x for c in combo for x in c],reverse=True)
lines=[l for l in open(f) if 'NOLATTICE' in l or l.startswith('OBSTRUCTED')][ST:ST+CNT]
for l in lines:
    rest=l.split(' ',3)[3]
    blocks=[ast.literal_eval(b.strip()) for b in rest.split('|')]
    d=sum(len(b[0]) for b in blocks); pts=[(0,)*d]; off=0
    for b in blocks:
        bd=len(b[0])
        for x in b:
            if any(x): y=[0]*d; y[off:off+bd]=x; pts.append(tuple(y))
        off+=bd
    n=len(pts); s='%d %d 1 '%(d,n)+' '.join(' '.join(map(str,q)) for q in pts)+'\n'
    res=[]
    for k in range(2,KM+1):
        for G in groups(k*n):
            o=subprocess.run([here+'/btile',','.join(map(str,G))],input=s,capture_output=True,text=True).stdout.strip()
            res.append(o.split(' Btried')[0].split(' nodes')[0])
            if 'FOUND' in o: break
    print(n,d,'TILES' if any('FOUND' in x for x in res) else 'none',res if any('FOUND' in x for x in res) else len(res),'|',rest.strip(),flush=True)
