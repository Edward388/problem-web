#!/usr/bin/env python3
"""FC-0 lemma try: one shared certificate for all connected graphs of a given N (off-diagonal basis keys, diagonal basis keys).
Run: work/tools/mac30.sh python3 fc0_lp_joint.py J,A,DiA,DiADi,P2,PtP,1d,1u,1p 1,d,u,p,d2,pu,Au,pd 5"""
import sys, itertools
import os
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from scipy.optimize import linprog
from graph_full import all_graphs, connected
exec(open(os.path.join(HERE,'fc0_lp.py')).read().split('def run')[0].split('from graph_full import all_graphs, connected')[1])
def diagb(A):
    N=len(A); d=A.sum(1); P=A/d[:,None]; pit=P.sum(0)
    return {'1':np.ones(N),'d':d,'u':1/d,'p':pit,'d2':d*d,'pu':pit/d,'Au':A@(1/d)/d,'pd':pit*d}
keys=sys.argv[1].split(','); dkeys=sys.argv[2].split(',')
Ns=[int(t) for t in sys.argv[3].split(',')]
rows=[];rhs=[]
for N in Ns:
  for g in all_graphs(N)[N]:
    e=list(g)
    if not connected(N,e): continue
    A=np.zeros((N,N))
    for u,v in e: A[u,v]=A[v,u]=1
    d=A.sum(1); P=A/d[:,None]; w=(P+P.T)/2; pit=P.sum(0)
    Bs=basis(A); Db=diagb(A)
    mats=[Bs[k] for k in keys]+[np.diag(Db[k]) for k in dkeys]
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
    rows.append(-bnd); rhs.append(0.0)
lp=linprog(np.zeros(len(rows[0])),A_ub=np.array(rows),b_ub=np.array(rhs),bounds=[(None,None)]*len(rows[0]),method='highs')
print(Ns,keys,dkeys,'status',lp.status, None if lp.status else np.round(lp.x,4))
