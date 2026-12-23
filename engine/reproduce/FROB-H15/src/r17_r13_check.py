#!/usr/bin/env python3
"""Second reading R13 checks PR2-1..4 on the 16.1 pair (logic of r16_l16_pair.py). Usage: r17_r13_check.py CURVES.json X"""
import sys, json, time
import numpy as np
t0=time.time()
cur=json.load(open(sys.argv[1])); X=int(sys.argv[2])
def sub(a,b): return (a[0]-b[0],a[1]-b[1])
byid={c['id']:c for c in cur}
E1,E2=byid[82],byid[83]
def primes(n):
    s=bytearray([1])*(n+1); s[0:2]=b'\x00\x00'
    for i in range(2,int(n**.5)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return [i for i in range(n+1) if s[i]]
def sqrtm1(p):
    for g in range(2,p):
        r=pow(g,(p-1)//4,p)
        if r*r%p==p-1: return r
def leg(a,p):
    a%=p
    return 0 if a==0 else (1 if pow(a,(p-1)//2,p)==1 else -1)
def bad(c):
    e=[tuple(z) for z in c['e']]; b=1
    for z in (sub(e[0],e[1]),sub(e[0],e[2]),sub(e[1],e[2])): b*=z[0]**2+z[1]**2
    return b
B=bad(E1)*bad(E2)
def ap(c,r,p,sq):
    x=np.arange(p,dtype=np.int64); v=np.ones(p,dtype=np.int64)
    for z in c['e']: v=v*((x-(z[0]+z[1]*r)%p)%p)%p
    return -int(np.where(v==0,0,np.where(sq[v],1,-1)).sum())
viol1=0; rows=[]
for p in primes(X):
    if p<=50 or p%4!=1 or B%p==0: continue
    r0=sqrtm1(p); sq=np.zeros(p,dtype=bool); sq[(np.arange(1,p,dtype=np.int64)**2)%p]=True
    ins=[]
    for r in (r0,p-r0):
        if leg(1+2*r,p)*leg(1-2*r,p)!=leg(5,p): viol1+=1
        inert=leg(1+2*r,p)==-1; ins.append(inert)
        if inert: rows.append((p,ap(E1,r,p,sq),ap(E2,r,p,sq)))
    if leg(5,p)==-1 and sum(ins)!=1: viol1+=1
    if leg(5,p)==1 and sum(ins)==1: viol1+=1
print('PR2-1 violations:',viol1)
h1=[t for t in rows if leg(t[0],5)==1]; h2=[t for t in rows if leg(t[0],5)==-1]
print('tau-prime P: half +-1 mod 5:',len(h1),' half +-2 mod 5:',len(h2))
def W(t,M): p,a,b=t; return (a*a-4*p)%M==0 and (b*b-4*p)%M==0
def W1(t,M,i): p=t[0]; a=t[i]; return (a*a-4*p)%M==0
for M in (5,32,160):
    print('M=%d joint share half+-1 %.4f (%d)  half+-2 %.4f (%d)'%(M,sum(W(t,M) for t in h1)/len(h1),sum(W(t,M) for t in h1),sum(W(t,M) for t in h2)/len(h2),sum(W(t,M) for t in h2)))
print('PR2-2 single-curve a^2=4p mod 5 in half+-2: E',sum(W1(t,5,1) for t in h2),"E'",sum(W1(t,5,2) for t in h2))
print('PR2-4 a or a\' not 2 mod 4 at tau-primes:',sum(1 for t in rows if t[1]%4!=2 or t[2]%4!=2))
print('elapsed %.1f s'%(time.time()-t0))
