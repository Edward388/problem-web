#!/usr/bin/env python3
"""Adviser's own verifier (round 77, H-DOWNSET-HASSE), written without reading btile.c / equi.c internals.
Modes:
  cert  SHAPE mods gens B   : check a periodic tiling certificate: phi(e_i)=gens[i] in G=Z_mods, phi injective on D,
                              translates phi(D)+b (b in B) disjoint and covering G.
  lattice SHAPE             : exhaustive search over all abelian groups of order |D| for a homomorphism bijective on D
                              (backtracking over generator images; points checked as soon as their support is assigned).
  local SHAPE p a           : exhaustive search over all abelian groups of order p^a for a homomorphism with all fibres
                              equal to |D|/p^a (backtracking with fibre caps).
SHAPE: a Python literal list of points, e.g. "[(0,0),(1,0)]". Prints a witness or NONE."""
import sys, itertools, ast
def parts(m,mx=None):
    if m==0: yield []; return
    if mx is None: mx=m
    for x in range(min(m,mx),0,-1):
        for r in parts(m-x,x): yield [x]+r
def fac(n):
    f={};q=2
    while q*q<=n:
        while n%q==0: f[q]=f.get(q,0)+1; n//=q
        q+=1
    if n>1: f[n]=f.get(n,0)+1
    return f
def groups(n):
    per=[[[p**e for e in pa] for pa in parts(a)] for p,a in fac(n).items()]
    for c in itertools.product(*per): yield [x for y in c for x in y]
class G:
    def __init__(s,mods):
        s.mods=mods; s.els=list(itertools.product(*[range(q) for q in mods])); s.idx={g:i for i,g in enumerate(s.els)}
        s.N=len(s.els)
        s.add=[[s.idx[tuple((u+v)%q for u,v,q in zip(a,b,mods))] for b in s.els] for a in s.els]
def prep(D):
    d=len(D[0]); D=sorted(D,key=lambda x:(max([i for i in range(d) if x[i]]+[-1]),x))
    byl=[[] for _ in range(d)]
    for x in D:
        nz=[i for i in range(d) if x[i]]
        if nz: byl[max(nz)].append(x)
    return d,byl
def img(H,x,gens):
    s=0
    for i,c in enumerate(x):
        for _ in range(c): s=H.add[s][gens[i]]
    return s
def search(D,H,cap):
    d,byl=prep(D); cnt=[0]*H.N; cnt[0]=1; gens=[0]*d
    if cap<1: return None
    def rec(i):
        if i==d: return True
        for g in range(H.N):
            gens[i]=g; added=[]; ok=True
            for x in byl[i]:
                h=img(H,x,gens)
                if cnt[h]>=cap: ok=False; break
                cnt[h]+=1; added.append(h)
            if ok and rec(i+1): return True
            for h in added: cnt[h]-=1
        return False
    return list(gens) if rec(0) else None
mode=sys.argv[1]; D=[tuple(x) for x in ast.literal_eval(sys.argv[2])]; n=len(D)
if mode=='cert':
    mods=ast.literal_eval(sys.argv[3]); gens=ast.literal_eval(sys.argv[4]); B=ast.literal_eval(sys.argv[5])
    H=G(mods); gi=[H.idx[tuple(g)] for g in gens]; A=[img(H,x,gi) for x in D]
    assert len(set(A))==n, 'not injective'
    cov=[0]*H.N
    for b in B:
        bi=H.idx[tuple(b)]
        for a in A: cov[H.add[a][bi]]+=1
    print('CERT', 'OK' if all(c==1 for c in cov) else 'BAD', 'G=',mods,'|D|=',n,'|B|=',len(B))
elif mode=='lattice':
    for mods in groups(n):
        H=G(mods); w=search(D,H,1)
        if w is not None: print('LATTICE G=',mods,'gens=',[H.els[g] for g in w]); sys.exit(0)
        print('none in',mods,flush=True)
    print('NONE lattice')
elif mode=='local':
    p,a=int(sys.argv[3]),int(sys.argv[4]); q=p**a; assert n%q==0
    for pa in parts(a):
        mods=[p**e for e in pa]; H=G(mods); w=search(D,H,n//q)
        if w is not None: print('LOCALOK p=%d G=%s gens=%s'%(p,mods,[H.els[g] for g in w])); sys.exit(0)
    print('LOCALFAIL p=%d'%p)
