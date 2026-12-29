#!/usr/bin/env python3
"""FC-0 inequality attempt (r70 H-ROBUST-AMP, 2026-12-29): enumerate connected graphs N <= 7 (duplicates removed by a
refined canonical form), compute T1, T2 (LEMMA_FC0 Sec. 2.2) and irregularity measures. Float exploration; exact checks in
fc0_irreg_exact.py. Run: work/tools/mac30.sh python3 fc0_irreg.py"""
import sys, os, itertools, pickle
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from graph_full import all_graphs, connected

def canon(N, edges):
    adj=[set() for _ in range(N)]
    for u,v in edges: adj[u].add(v); adj[v].add(u)
    col=[len(adj[v]) for v in range(N)]
    for _ in range(N):
        sig=[(col[v],tuple(sorted(col[u] for u in adj[v]))) for v in range(N)]
        keys=sorted(set(sig)); new=[keys.index(s) for s in sig]
        if new==col: break
        col=new
    classes={}
    for v in range(N): classes.setdefault(col[v],[]).append(v)
    cl=[classes[k] for k in sorted(classes)]
    best=None
    for perms in itertools.product(*[itertools.permutations(c) for c in cl]):
        order=[v for p in perms for v in p]; pos={v:i for i,v in enumerate(order)}
        e=tuple(sorted(tuple(sorted((pos[u],pos[v]))) for u,v in edges))
        if best is None or e<best: best=e
    return (tuple(sorted(col)),best)

def graphs_upto(nmax):
    out=[]
    for N in range(3,7):
        for g in all_graphs(N)[N]:
            e=list(g)
            if connected(N,e): out.append((N,tuple(sorted(tuple(sorted(x)) for x in e))))
    if nmax>=7:
        seen=set()
        for g in all_graphs(6)[6]:
            e=[tuple(x) for x in g]
            for mask in range(1,64):
                ee=e+[(i,6) for i in range(6) if mask>>i&1]
                if not connected(7,ee): continue
                c=canon(7,ee)
                if c in seen: continue
                seen.add(c); out.append((7,c[1]))
    return out

def quantities(N, edges):
    A=np.zeros((N,N))
    for u,v in edges: A[u,v]=A[v,u]=1
    d=A.sum(1); P=A/d[:,None]; w=(P+P.T)/2; pit=P.sum(0)
    L=np.diag(w.sum(1))-w
    # Phi: L Phi + Phi L = 1 off-diagonal, Phi_aa = 0 ; solve on pairs
    pairs=[(a,b) for a in range(N) for b in range(a+1,N)]; idx={p:k for k,p in enumerate(pairs)}
    M=np.zeros((len(pairs),len(pairs)))
    for (a,b),k in idx.items():
        for u in range(N):
            for wt,o,f in ((w[u,a],u,b),(w[u,b],u,a)):
                if wt==0: continue
                M[k,k]+=wt
                if o!=f: M[k,idx[(min(o,f),max(o,f))]]-=wt
    x=np.linalg.solve(M,np.ones(len(pairs)))
    Phi=np.zeros((N,N))
    for (a,b),k in idx.items(): Phi[a,b]=Phi[b,a]=x[k]
    R=Phi.sum(0)
    T1=N*(N-2)/2-np.trace(P@Phi@P.T); T2=((pit-1)*R).sum()/N
    return dict(A=A,d=d,P=P,w=w,pit=pit,L=L,Phi=Phi,R=R,T1=T1,T2=T2)

if __name__=='__main__':
    gs=graphs_upto(7)
    from collections import Counter
    print('graphs per N', Counter(N for N,_ in gs))
    pickle.dump(gs,open(os.path.join(HERE,'out','fc0_graphs7.pkl'),'wb'))
