import sys,os,time
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
from fractions import Fraction as Fr
import bridge_lumped as A
from lumped_kab import rho_kn, Dual
t=time.time()
for lam in [Fr(0),Fr(1,2),Fr(1),Fr(37,101)]:
    for r in [Fr(1001,1000),Fr(3,2)]:
        a,_,_=A.solve(*A.complete(7),r,lam); b=rho_kn(7,r,lam); assert a==b,(lam,r,a,b)
v,_,n=A.solve(*A.bridged(3,4),Dual(1,1),Fr(1,2)); k,_,_=A.solve(*A.complete(7),Dual(1,1),Fr(1,2))
print('n',n,'rho(1)',v.v,"D'(1)",v.d-k.d, v.d-k.d==Fr(97415,458845506))
v,_,n=A.solve(*A.bridged(4,4),Dual(1,1),Fr(1,2)); k,_,_=A.solve(*A.complete(8),Dual(1,1),Fr(1,2))
print("K4-K4 D'(1)",v.d-k.d, v.d-k.d==Fr(211,185248))
t2=time.time(); a,_,_=A.solve(*A.bridged(3,4),Fr(1001,1000),Fr(1,2)); print('one solve r=1.001',round(time.time()-t2,2),'s')
print(round(time.time()-t,1),'s')
