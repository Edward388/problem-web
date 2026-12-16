"""zideal.py (window 6, round 2, T route agent, 2026-12-14).
Lower Bruhat ideal [e,v] of a Coxeter group from a reduced word of v (subword property), all KL polynomials
P_{x,y} inside the ideal by the standard recursion (valid on a lower ideal), and for chosen intervals [u,v]:
  F_{u,v} = rank sizes, Z_{u,v} = sum_x q^{l(u,x)} P_{x,v}, K = Z - F.
Elements are matrices of the geometric representation, keyed by rounding (lengths <= ~20 are safe).
Usage as a module: build(M, word) -> object with .L, .P, .word(), .zf(u) ; M = Coxeter matrix (0 = infinity).
"""
import math, itertools, numpy as np

def lc(a):
    nz=[i for i,c in enumerate(a) if c]
    if not nz: return True
    if nz[-1]-nz[0]+1!=len(nz): return False
    return all(a[i]*a[i]>=a[i-1]*a[i+1] for i in range(1,len(a)-1))

def add(a,b):
    m=max(len(a),len(b)); x=[0]*m
    for i,c in enumerate(a): x[i]+=c
    for i,c in enumerate(b): x[i]+=c
    while x and x[-1]==0: x.pop()
    return x
def shift(a,k): return [0]*k+list(a) if a else []

class _Tab:
    """Elements keyed by their matrix entries rounded to 6 decimals, with a tolerant lookup: an entry that lies within
    1e-3 (in units of 1e-6) of a rounding boundary is also tried on the other side, so floating-point noise near a
    boundary cannot split one element into two (2026-12-16 fix: the plain rounded key stopped six length-18 runs of
    (7,7,7), (8,8,8) with StopIteration)."""
    def __init__(self): self.d={}
    @staticmethod
    def _cands(m):
        x=np.asarray(m).flatten()*1e6; base=np.round(x); fr=x-base
        k=tuple(int(v) for v in base); out=[k]
        near=[i for i in range(len(x)) if abs(abs(fr[i])-0.5)<1e-3]
        for mask in range(1,1<<len(near)):
            kk=list(k)
            for j,i in enumerate(near):
                if mask>>j&1: kk[i]+= 1 if fr[i]>0 else -1
            out.append(tuple(kk))
        return out
    def get(self,m,default=None):
        for k in self._cands(m):
            if k in self.d: return self.d[k]
        return default
    def add(self,m,val):
        c=self._cands(m)
        for k in c:
            if k in self.d: return self.d[k]
        self.d[c[0]]=val; return val

class Ideal:
    def __init__(self, M, word):
        r=len(M); self.r=r
        bf=lambda m: -1.0 if m==0 else -math.cos(math.pi/m)
        B=np.array([[1.0 if i==j else bf(M[i][j]) for j in range(r)] for i in range(r)])
        S=[np.eye(r)-2*np.outer(np.eye(r)[i],B[i]) for i in range(r)]
        # elements by BFS restricted to subword products (all subwords of the word)
        I=np.eye(r)
        # generate set of subword products incrementally: prefix sets
        tab=_Tab(); elems=[I]; tab.add(I,0)
        for s in word:
            for a in range(len(elems)):
                mm=S[s]@elems[a]  # left multiplication: word read left to right as product s1 s2 ... ; we build right-to-left
                if tab.add(mm,len(elems))==len(elems): elems.append(mm)
        # note: products built as s_k ... s_1 order; we used reversed word so pass word reversed by caller convention
        # lengths by BFS from identity inside the set
        N=len(elems); e=0
        LM=[[tab.get(S[s]@elems[a],-1) for s in range(r)] for a in range(N)]
        L=[-1]*N; L[e]=0; frontier=[e]; d=0
        while frontier:
            d+=1; nf=[]
            for a in frontier:
                for s in range(r):
                    b=LM[a][s]
                    if b>=0 and L[b]<0: L[b]=d; nf.append(b)
            frontier=nf
        if min(L)<0: raise RuntimeError("element not reached from e (key fault)")
        self.N=N; self.L=L; self.LM=LM; self.e=e
        order=sorted(range(N),key=lambda w:L[w])
        ln=lambda x: L[x] if x>=0 else 10**9
        P=[None]*N; P[e]={e:[1]}
        for w in order[1:]:
            s=next(i for i in range(r) if LM[w][i]>=0 and L[LM[w][i]]<L[w]); v=LM[w][s]
            Pv=P[v]; Pw={}; zs=[]
            for z,pol in Pv.items():
                if z==v: continue
                dd=L[v]-L[z]
                if dd%2==1 and len(pol)==(dd-1)//2+1 and ln(LM[z][s])<L[z]: zs.append((z,pol[-1]))
            cand=set(Pv.keys())|set(LM[x][s] for x in Pv if LM[x][s]>=0)
            for x in cand:
                sx=LM[x][s]; c=1 if ln(sx)<L[x] else 0
                rr=add(shift(Pv.get(sx,[]),1-c), shift(Pv.get(x,[]),c))
                for z,m in zs:
                    if x in P[z]: rr=add(rr,[-m*a for a in shift(P[z][x],(L[w]-L[z])//2)])
                if rr: Pw[x]=rr
            P[w]=Pw
        self.P=P
        self.top=max(range(N),key=lambda w:L[w])
    def word(self,w):
        out=[]
        while w!=self.e:
            s=next(i for i in range(self.r) if self.LM[w][i]>=0 and self.L[self.LM[w][i]]<self.L[w]); out.append(s); w=self.LM[w][s]
        return out
    def zf(self,u,v=None):
        v=self.top if v is None else v
        m=self.L[v]-self.L[u]; z=[0]*(m+1); f=[0]*(m+1)
        for y,p in self.P[v].items():
            if u in self.P[y]:
                f[self.L[y]-self.L[u]]+=1
                for i,a in enumerate(p): z[self.L[y]-self.L[u]+i]+=a
        return f,z

def build(M, word1):
    """word1: 1-based node list read left to right (as in the AG-D4 tables)."""
    w=[a-1 for a in word1][::-1]
    return Ideal(M, w)

def tri(a,b,c):
    """nodes 1,2,3 with m12=a, m13=b, m23=c; 0 = infinity"""
    return [[1,a,b],[a,1,c],[b,c,1]]
