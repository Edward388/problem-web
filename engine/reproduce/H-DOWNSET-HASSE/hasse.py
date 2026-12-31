#!/usr/bin/env python3
"""Hasse-principle test for lattice tilings of wedges (round 77).
For wedges of 2..K blocks (down-sets in d<=BD, size<=BS, each using all its coordinates), total dim<=8, composite |D|<=NMAX:
 local test: for each p^a || |D|, some abelian group H_p of order p^a and hom with equal fibres (equi);
 lattice test: some abelian group H of order |D| with a hom bijective on D (btile with index 1).
Prints LOCALFAIL / LATTICE / LOCALOK_NOLATTICE (the interesting class). Usage: hasse.py K BD BS NMAX start count"""
import sys, itertools, subprocess, os
K,BD,BS,NMAX,ST,CNT=map(int,sys.argv[1:7])
here=os.path.dirname(os.path.abspath(__file__))
def downsets(d,nmax):
    perms=list(itertools.permutations(range(d)))
    canon=lambda S: min(tuple(sorted(tuple(x[q[i]] for i in range(d)) for x in S)) for q in perms)
    level={canon([(0,)*d])}; out=[]
    for n in range(2,nmax+1):
        new=set()
        for S in level:
            Ss=set(S)
            for x in list(Ss):
                for i in range(d):
                    y=list(x); y[i]+=1; y=tuple(y)
                    if y in Ss: continue
                    if all(y[j]==0 or tuple(y[k]-(k==j) for k in range(d)) in Ss for j in range(d)):
                        new.add(canon(Ss|{y}))
        level=new
        out+= [S for S in level if all(any(x[i] for x in S) for i in range(d))]
    return out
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
    f=fac(n); per=[[ [p**e for e in pa] for pa in parts(a)] for p,a in f.items()]
    for combo in itertools.product(*per):
        yield sorted([x for c in combo for x in c],reverse=True)
def run(prog,G,s):
    r=subprocess.run([here+'/'+prog,','.join(map(str,G))],input=s,capture_output=True,text=True)
    return r.stdout
blocks=[]
for d in range(1,BD+1):
    for S in downsets(d,BS): blocks.append(S)
combos=[]
for k in range(2,K+1):
    for c in itertools.combinations_with_replacement(range(len(blocks)),k):
        dim=sum(len(blocks[i][0]) for i in c); n=1+sum(len(blocks[i])-1 for i in c)
        if dim<=8 and n<=NMAX and len(fac(n))>0 and not (len(fac(n))==1 and list(fac(n).values())[0]==1):
            combos.append(c)
print('#combos',len(combos),file=sys.stderr)
for c in combos[ST:ST+CNT]:
    d=sum(len(blocks[i][0]) for i in c); pts=[(0,)*d]; off=0
    for i in c:
        b=blocks[i]; bd=len(b[0])
        for x in b:
            if any(x): y=[0]*d; y[off:off+bd]=x; pts.append(tuple(y))
        off+=bd
    n=len(pts); s='%d %d 1 '%(d,n)+' '.join(' '.join(map(str,q)) for q in pts)+'\n'
    desc=' | '.join(str(list(blocks[i])) for i in c)
    ok=True
    for p,a in fac(n).items():
        if not any('FOUND' in run('equi',[p**e for e in pa],s) for pa in parts(a)):
            ok=False; print('LOCALFAIL p=%d n=%d d=%d'%(p,n,d),desc); break
    if not ok: continue
    if any('FOUND' in run('btile',G,s) for G in groups(n)):
        print('LATTICE n=%d d=%d'%(n,d),desc)
    else:
        print('LOCALOK_NOLATTICE n=%d d=%d'%(n,d),desc,flush=True)
