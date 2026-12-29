import sys,os,pickle,json
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
from fractions import Fraction as Fr
import fc0_phi_core as C
rows=pickle.load(open(os.path.join(HERE,'out','fc0_rows7.pkl'),'rb'))
neg=[(r[0],r[1],r[2]+r[3]) for r in rows if r[2]+r[3]< 1e-9 and r[4]]
print('float S<=0 nonregular:',len(neg))
for N,e,s in sorted(neg,key=lambda z:z[2]):
    D,_,_,_=C.deriv(N,list(e))
    print(N,list(e),'S_float',round(s,6),'D_exact',D,float(D))
