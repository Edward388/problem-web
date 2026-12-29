#!/usr/bin/env python3
"""FC-0 lemma try (r70 H-ROBUST-AMP): weak-selection derivative at lambda = 1/2 from the meeting-time system Phi of the
symmetric neutral process (rates w_uv = (A_uv/2)(1/d_u + 1/d_v)); checked exactly against Code B (out/FC1_U0b.jsonl, r = w rows).
Run: work/tools/mac30.sh python3 fc0_phi.py"""
import sys, json
import os
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from fractions import Fraction as Fr
from graph_full import all_graphs, connected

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

ref={}
for line in open(os.path.join(HERE,'out','FC1_U0b.jsonl')):
    j=json.loads(line)
    if j['r']=='w': ref[(j['N'],j['edges'])]=Fr(j['D'])
bad=0;n=0
for N in range(3,7):
    for g in all_graphs(N)[N]:
        e=list(g)
        if not connected(N,e): continue
        D=deriv(N,e)[0]; n+=1
        r=ref.get((N,str(e)))
        if r is None: print('noref',N,e); continue
        if r!=D: bad+=1; print('MISMATCH',N,e,D,r)
print('checked',n,'mismatch',bad)

# ---- decomposition gap = T1 + T2 ----
def parts(N,edges):
    A=[[0]*N for _ in range(N)]
    for u,v in edges: A[u][v]=A[v][u]=1
    d=[sum(r) for r in A]
    D,B,C,Phi=deriv(N,edges)
    pairs=[(a,b) for a in range(N) for b in range(a+1,N)]; idx={p:k for k,p in enumerate(pairs)}
    P=lambda a,b: Fr(0) if a==b else Phi[idx[(min(a,b),max(a,b))]]
    pit=[sum(Fr(A[u][v],d[u]) for u in range(N)) for v in range(N)]
    R=[sum(P(x,v) for x in range(N)) for v in range(N)]
    t1=Fr(N*(N-2),2)-C; t2=sum((pit[v]-1)*R[v] for v in range(N))/N
    return t1,t2,t1+t2,-2*N*N*D
cnt={'t1neg':0,'t2neg':0,'n':0,'chk':0}
for N in range(3,7):
    for g in all_graphs(N)[N]:
        e=list(g)
        if not connected(N,e): continue
        t1,t2,s,gap=parts(N,e); cnt['n']+=1
        cnt['chk']+= (s!=gap)
        cnt['t1neg']+= t1<0; cnt['t2neg']+= t2<0
print('T1 = N(N-2)/2 - tr(P Phi P^T), T2 = (1/N) sum_v (pit_v - 1) R_v:', cnt)
for a,b in [(1,3),(1,5),(2,4),(3,5)]:
    N=a+b; print((a,b),[float(z) for z in parts(N,[(i,a+j) for i in range(a) for j in range(b)])])
