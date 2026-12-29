
import sys; import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import graph_full as B, lumped_kab as A
from fractions import Fraction as Fr
import time
t=time.time()
L=B.all_graphs(6)
print('all graphs', {N:len(L[N]) for N in L}, 'connected', {N:sum(B.connected(N,g) for g in L[N]) for N in L}, round(time.time()-t,1))
bad=0
for N in range(3,7):
  for r in (Fr(1001,1000),Fr(11,10)):
    for lam in (Fr(0),Fr(1,2),Fr(1)):
      Kn=B.simple_graph(N,[(i,j) for i in range(N) for j in range(i+1,N)])
      if B.fixation_uniform(Kn,r,lam)!=A.rho_kn(N,r,lam): bad+=1; print('KN mismatch',N,r,lam)
      for a in range(1,N//2+1):
        if B.fixation_uniform(B.complete_bipartite(a,N-a),r,lam)!=A.rho_kab(a,N-a,r,lam): bad+=1; print('KAB mismatch',a,N-a,r,lam)
print('mismatches',bad, round(time.time()-t,1))
