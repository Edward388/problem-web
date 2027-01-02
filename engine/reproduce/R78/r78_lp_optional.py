"""Optional floating-point LP (needs numpy and scipy): gamma_min(k,d) over all shortest-path oblivious routings
(flow formulation with the per-channel assignment dual). Usage: python3 r78_lp_optional.py k d min   (or "all" for gamma*)."""
import sys, itertools, time
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
k=int(sys.argv[1]); d=int(sys.argv[2]); minimal = (sys.argv[3]=='min') if len(sys.argv)>3 else True
nodes=list(itertools.product(range(k),repeat=d)); idx={v:i for i,v in enumerate(nodes)}; n=len(nodes)
ch=[]
for v in nodes:
    for i in range(d):
        for s in (1,-1):
            w=list(v); w[i]+=s
            if 0<=w[i]<k: ch.append((idx[v],idx[tuple(w)]))
cid={c:j for j,c in enumerate(ch)}; C=len(ch)
# variables: gamma, then per (pair, channel-in-box) flow f, then u[c][s], v[c][t]
# flow formulation restricted to minimal DAG of each pair (minimal) or all channels (general)
nv=1; fvar={}  # (p, c) -> var
pairs=[(s,t) for s in range(n) for t in range(n) if s!=t]
def inbox(a,b,x):
    return all(min(a[i],b[i])<=x[i]<=max(a[i],b[i]) for i in range(d))
pairch={}
for p,(s,t) in enumerate(pairs):
    a,b=nodes[s],nodes[t]; L=[]
    for j,(x,y) in enumerate(ch):
        X,Y=nodes[x],nodes[y]
        if minimal:
            if not(inbox(a,b,X) and inbox(a,b,Y)): continue
            i=[q for q in range(d) if X[q]!=Y[q]][0]
            if (Y[i]-X[i])*(b[i]-a[i])<=0: continue
        L.append(j); fvar[(p,j)]=nv; nv+=1
    pairch[p]=L
ubase=nv; nv+=C*n; vbase=nv; nv+=C*n
rows=[];cols=[];vals=[];rhs=[]; r=0
# inequalities: f_{p,c} - u_c(s) - v_c(t) <= 0
for p,(s,t) in enumerate(pairs):
    for j in pairch[p]:
        rows+= [r,r,r]; cols+=[fvar[(p,j)], ubase+j*n+s, vbase+j*n+t]; vals+=[1,-1,-1]; rhs.append(0); r+=1
# dual feasibility for all (s,t) incl. s=t with no flow on c: -u_c(s) - v_c(t) <= 0
have=set(fvar.keys())
pidx={pr:p for p,pr in enumerate(pairs)}
for j in range(C):
    for s in range(n):
        for t in range(n):
            p=pidx.get((s,t))
            if p is not None and (p,j) in have: continue
            rows+=[r,r]; cols+=[ubase+j*n+s, vbase+j*n+t]; vals+=[-1,-1]; rhs.append(0); r+=1
# sum u_c + sum v_c - gamma <= 0
for j in range(C):
    rows+=[r]*(2*n+1); cols+=[ubase+j*n+s for s in range(n)]+[vbase+j*n+t for t in range(n)]+[0]; vals+=[1]*(2*n)+[-1]; rhs.append(0); r+=1
Aub=coo_matrix((vals,(rows,cols)),shape=(r,nv)).tocsr(); bub=np.array(rhs,float)
# flow conservation equalities
rows=[];cols=[];vals=[];beq=[]; r=0
for p,(s,t) in enumerate(pairs):
    for x in range(n):
        ent=[]
        for j in pairch[p]:
            a,b=ch[j]
            if a==x: ent.append((fvar[(p,j)],1))
            if b==x: ent.append((fvar[(p,j)],-1))
        rh = 1 if x==s else (-1 if x==t else 0)
        if not ent and rh==0: continue
        for c_,v_ in ent: rows.append(r); cols.append(c_); vals.append(v_)
        beq.append(rh); r+=1
Aeq=coo_matrix((vals,(rows,cols)),shape=(r,nv)).tocsr()
bounds=[(0,None)]*nv
for q in range(ubase,nv): bounds[q]=(None,None)
c=np.zeros(nv); c[0]=1
t0=time.time()
res=linprog(c,A_ub=Aub,b_ub=bub,A_eq=Aeq,b_eq=np.array(beq,float),bounds=bounds,method='highs')
print('k',k,'d',d,'minimal' if minimal else 'general','status',res.status,'gamma',res.fun,'vars',nv,'rows',Aub.shape[0]+Aeq.shape[0],'sec',round(time.time()-t0,2))
