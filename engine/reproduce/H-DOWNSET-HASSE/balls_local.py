#!/usr/bin/env python3
"""Adviser code (round 77, H-DOWNSET-HASSE): local tests L_p for the limited-magnitude balls
B(n,t,k,0) = {x in [0,k]^n : at most t nonzero coordinates} (Wei-Schwartz). Written independently of equi.c.
A homomorphism Z^n -> H is given by the images h_1..h_n; by the S_n symmetry of the ball only the multiset matters,
so we enumerate count vectors c_g (g in H, sum c_g = n). For each, the image distribution of the ball is computed by a
DP over group elements and compared with the uniform one. Usage: balls_local.py n t k p a  (tests every abelian group
of order p^a; prints PASS with a witness or FAIL with the number of multisets tried)."""
import sys, itertools
from math import comb
n,t,k,p,a=map(int,sys.argv[1:6])
def parts(m,mx=None):
    if m==0: yield []; return
    if mx is None: mx=m
    for x in range(min(m,mx),0,-1):
        for r in parts(m-x,x): yield [x]+r
def compositions(total,parts_):
    if parts_==1: yield (total,); return
    for i in range(total,-1,-1):
        for r in compositions(total-i,parts_-1): yield (i,)+r
N=p**a
for pa in parts(a):
    mods=[p**e for e in pa]
    els=list(itertools.product(*[range(q) for q in mods]))
    idx={g:i for i,g in enumerate(els)}
    add=lambda x,y: tuple((u+v)%q for u,v,q in zip(x,y,mods))
    mul=lambda v,g: tuple((v*u)%q for u,q in zip(g,mods))
    target=sum(comb(n,j)*k**j for j in range(t+1))//N
    # per element g and count c: list over j'=0..min(c,t) of distribution over H (as dict idx->count)
    cache={}
    def contrib(g,c):
        key=(g,c)
        if key in cache: return cache[key]
        one={idx[mul(v,g)]:1 for v in range(1,k+1)}
        # multiplicity: values v with same image accumulate
        one={}
        for v in range(1,k+1):
            h=idx[mul(v,g)]; one[h]=one.get(h,0)+1
        res=[]; cur={idx[els[0]]:1}
        for jp in range(0,min(c,t)+1):
            res.append({h:comb(c,jp)*w for h,w in cur.items()})
            nxt={}
            for h,w in cur.items():
                for h2,w2 in one.items():
                    s=idx[add(els[h],els[h2])]; nxt[s]=nxt.get(s,0)+w*w2
            cur=nxt
        cache[key]=res; return res
    tried=0
    for comp in compositions(n,N):
        tried+=1
        # DP: state[j] = dict sum->count
        st=[{0:1}]+[{} for _ in range(t)]
        for gi,c in enumerate(comp):
            if c==0: continue
            cb=contrib(els[gi],c); ns=[{} for _ in range(t+1)]
            for j in range(t+1):
                for s,w in st[j].items():
                    for jp,dist in enumerate(cb):
                        if j+jp>t: break
                        for h,w2 in dist.items():
                            r=idx[add(els[s],els[h])]; ns[j+jp][r]=ns[j+jp].get(r,0)+w*w2
            st=ns
        tot=[0]*N
        for j in range(t+1):
            for s,w in st[j].items(): tot[s]+=w
        if all(x==target for x in tot):
            print('PASS n=%d t=%d k=%d p=%d a=%d H=%s counts=%s'%(n,t,k,p,a,mods,comp)); sys.exit(0)
    print('FAILgroup n=%d t=%d k=%d H=%s multisets=%d'%(n,t,k,mods,tried))
print('FAIL n=%d t=%d k=%d p=%d a=%d'%(n,t,k,p,a))
