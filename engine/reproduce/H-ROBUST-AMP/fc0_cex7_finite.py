import sys,os,time
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
from fractions import Fraction as Fr
import graph_full as B
from lumped_kab import rho_kn
e=[(0, 1), (0, 2), (1, 2), (2, 6), (3, 4), (3, 5), (3, 6), (4, 5), (4, 6), (5, 6)]
W=B.simple_graph(7,e)
for r in [Fr(sys.argv[1])]:
    t=time.time(); D=B.fixation_uniform(W,r,Fr(1,2))-rho_kn(7,r,Fr(1,2))
    print('r',r,'D(r) =',float(D),'sign',(D>0)-(D<0),round(time.time()-t,1),'s')
