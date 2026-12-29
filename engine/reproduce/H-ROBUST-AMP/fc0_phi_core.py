"""Core of fc0_phi.py (deriv only, no module-level checks); copied 2026-12-29 for import."""
#!/usr/bin/env python3
"""FC-0 lemma try (r70 H-ROBUST-AMP): weak-selection derivative at lambda = 1/2 from the meeting-time system Phi of the
symmetric neutral process (rates w_uv = (A_uv/2)(1/d_u + 1/d_v)); checked exactly against Code B (out/FC1_U0b.jsonl, r = w rows).
Run: work/tools/mac30.sh python3 fc0_phi.py"""
import sys, json
import os
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from fractions import Fraction as Fr


def solve(M, b):
    n=len(M); A=[row[:]+[b[i]] for i,row in enumerate(M)]
    for c in range(n):
        p=next(i for i in range(c,n) if A[i][c]!=0); A[c],A[p]=A[p],A[c]
        pv=A[c][c]; A[c]=[x/pv for x in A[c]]
        for i in range(n):
            if i!=c and A[i][c]!=0:
                f=A[i][c]; A[i]=[x-f*y for x,y in zip(A[i],A[c])]
    return [A[i][n] for i in range(n)]

def deriv(N, edges):
    A=[[0]*N for _ in range(N)]
    for u,v in edges: A[u][v]=A[v][u]=1
    d=[sum(r) for r in A]
    w=[[Fr(A[u][v],2)*(Fr(1,d[u])+Fr(1,d[v])) for v in range(N)] for u in range(N)]
    pairs=[(a,b) for a in range(N) for b in range(a+1,N)]; idx={p:k for k,p in enumerate(pairs)}
    def key(a,b):
        return None if a==b else idx[(min(a,b),max(a,b))]
    M=[[Fr(0)]*len(pairs) for _ in pairs]
    for (a,b),k in idx.items():
        for u in range(N):
            for (wt,o,fixed) in ((w[u][a],u,b),(w[u][b],u,a)):
                if wt==0: continue
                M[k][k]+=wt
                kk=key(o,fixed)
                if kk is not None: M[k][kk]-=wt
    Phi=solve(M,[Fr(1)]*len(pairs))
    P=lambda a,b: Fr(0) if a==b else Phi[key(a,b)]
    pit=[sum(Fr(A[u][v],d[u]) for u in range(N)) for v in range(N)]
    R=[sum(P(x,v) for x in range(N)) for v in range(N)]
    B=sum(Fr(A[u][v],d[u])*P(u,v) for u in range(N) for v in range(N)) - Fr(1,N)*sum((pit[v]-1)*R[v] for v in range(N))
    C=sum(Fr(1,d[v]**2)*A[v][a]*A[v][b]*P(a,b) for v in range(N) for a in range(N) for b in range(N))
    rho1=(B+C)/(2*N*N)
    return rho1 - Fr(2*N-3,4*N), B, C, Phi

