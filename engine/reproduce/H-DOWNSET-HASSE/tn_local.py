#!/usr/bin/env python3
"""Local (p-primary) tests for the exponent tiles T_n = {(v_p(m))_p : 1 <= m <= n} (round 77).
For q^a || n with a = 1 the test asks for a completely additive f: {1..n} -> Z_q (values on primes) with each residue
taken n/q times. Random restarts + greedy fill using primes that occur once. Prints a witness per q or FAIL.
Usage: tn_local.py n [seed]"""
import sys, random
n=int(sys.argv[1]); random.seed(int(sys.argv[2]) if len(sys.argv)>2 else 1)
P=[p for p in range(2,n+1) if all(p%r for r in range(2,int(p**.5)+1))]
def fact(m):
    out=[]
    for p in P:
        while m%p==0: out.append(p); m//=p
    return out
F={m:fact(m) for m in range(1,n+1)}
def fac(x):
    f={};q=2
    while q*q<=x:
        while x%q==0: f[q]=f.get(q,0)+1; x//=q
        q+=1
    if x>1: f[x]=f.get(x,0)+1
    return f
single=[p for p in P if 2*p>n]
for q,a in fac(n).items():
    if a!=1: print('q=%d a=%d: prime power test not implemented'%(q,a)); continue
    target=n//q; ok=False
    for it in range(20000):
        f={p:random.randrange(q) for p in P if p not in single}
        c=[0]*q
        for m in range(1,n+1):
            if any(p in single for p in F[m]): continue
            c[sum(f[p] for p in F[m])%q]+=1
        if max(c)>target: continue
        need=[]
        for r in range(q): need+= [r]*(target-c[r])
        if len(need)!=len(single): continue
        for p,r in zip(single,need): f[p]=r
        c2=[0]*q
        for m in range(1,n+1): c2[sum(f[p] for p in F[m])%q]+=1
        assert all(v==target for v in c2)
        print('q=%d PASS witness f='%q+','.join('%d:%d'%(p,f[p]) for p in P)); ok=True; break
    if not ok: print('q=%d no witness found (not a proof of failure)'%q)
