#!/usr/bin/env python3
"""FC-0 lemma try: per-graph LP certificate F(x) >= (Q - I) h_K(x) on all states, h_K = x^T K x, K = free diagonal + span of named
off-diagonal matrices, boundary term >= 0. Float (scipy HiGHS), exploratory only. Run: work/tools/mac30.sh python3 fc0_lp.py J,A,DiA,DiADi,P2,PtP,1d,1u,1p"""
import sys, itertools
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import linprog
from graph_full import all_graphs, connected
def basis(A):
    N=len(A); d=A.sum(1); P=A/d[:,None]; pit=P.sum(0); one=np.ones(N); Di=np.diag(1/d)
    B={'J':np.outer(one,one),'A':A,'DiA':Di@A+A@Di,'DiADi':Di@A@Di,'A2':A@A,'P2':P@P.T,'PtP':P.T@P,
       'dd':np.outer(d,d),'uu':np.outer(1/d,1/d),'pp':np.outer(pit,pit),
       '1d':np.outer(one,d)+np.outer(d,one),'1u':np.outer(one,1/d)+np.outer(1/d,one),'1p':np.outer(one,pit)+np.outer(pit,one)}
    return {k:v-np.diag(np.diag(v)) for k,v in B.items()}
def run(N,edges,keys):
    A=np.zeros((N,N))
    for u,v in edges: A[u,v]=A[v,u]=1
    d=A.sum(1); P=A/d[:,None]; w=(P+P.T)/2; pit=P.sum(0)
    Bs=basis(A); mats=[Bs[k] for k in keys]+[np.diag(np.eye(N)[i]) for i in range(N)]
    rows=[];rhs=[]
    for s in itertools.product([0,1],repeat=N):
        x=np.array(s,float); n=x.sum()
        if n==0 or n==N: continue
        m=P@x
        E=sum(w[u,v]*x[u]*(1-x[v]) for u in range(N) for v in range(N))
        F=(N-2)/(N-1)*E-(m*(1-m)).sum()-(0.5-n/N)*((1-pit)*x).sum()
        coef=np.zeros(len(mats))
        for u in range(N):
            for v in range(N):
                if w[u,v]==0 or x[u]==x[v]: continue
                y=x.copy(); y[v]=x[u]
                for k,M in enumerate(mats): coef[k]+=w[u,v]/N*(y@M@y-x@M@x)
        rows.append(coef); rhs.append(F)
    bnd=np.array([M.sum()-np.trace(M) for M in mats])/N
    lp=linprog(-bnd,A_ub=np.array(rows),b_ub=np.array(rhs),bounds=[(None,None)]*len(mats),method='highs')
    return lp.status, (-lp.fun if lp.status==0 else None)
keys=sys.argv[1].split(',') if len(sys.argv)>1 and sys.argv[1] else []
bad=[]
for N in range(3,7):
    for g in all_graphs(N)[N]:
        e=list(g)
        if not connected(N,e): continue
        st,val=run(N,e,keys)
        if st!=0 or val< -1e-9: bad.append((N,e,st,val))
print(keys,'fail',len(bad),bad[:3])
