import sys,os,time
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
from fractions import Fraction as Fr
import graph_full as B
from lumped_kab import rho_kn, Dual
e=[(0, 1), (0, 2), (1, 2), (2, 6), (3, 4), (3, 5), (3, 6), (4, 5), (4, 6), (5, 6)]
t=time.time()
W=B.simple_graph(7,e)
v=B.fixation_uniform(W, Dual(1,1), Fr(1,2)); k=rho_kn(7, Dual(1,1), Fr(1,2))
print('rho(1)',v.v,'Code B D_prime',v.d-k.d, float(v.d-k.d), round(time.time()-t,1),'s')
