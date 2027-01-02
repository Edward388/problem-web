
from fractions import Fraction as F
import math,cmath
A=1.4e-3;B=3.5e-4;D=50.0;al=0.011
def eig(ti):
    x=1.0/(ti/al)  # 1/(tau alpha) = ti/al
    x=ti/al
    r2=B/(A-x); r=math.sqrt(r2); S0=x/r
    J=[[-al*r,-0.5*al*S0/r],[2*D, D*r**-3*(3*x-2*A)]]
    tr=J[0][0]+J[1][1]; det=J[0][0]*J[1][1]-J[0][1]*J[1][0]
    d=cmath.sqrt(tr*tr-4*det)
    return r2, S0, (tr+d)/2,(tr-d)/2
for ti_pct in [8.4e-4,1.2e-3,1.4e-3]:
    ti=ti_pct/100
    print(ti_pct, eig(ti))
print('Aalpha',A*al,'2/3',2*A*al/3,'alphamax',4*A**3*D/(243*B**2),'rc2',3*B/A)
# bisect stability boundaries in tau^-1 (trace=0)
def tr(ti):
    x=ti/al; r2=B/(A-x); r=math.sqrt(r2)
    return -al*r + D*r**-3*(3*x-2*A)
import numpy as np
ts=np.linspace(2*A*al/3*1.0001, A*al*0.99999, 200001)
v=[tr(t) for t in ts]
ch=[ts[i] for i in range(len(ts)-1) if (v[i]>0)!=(v[i+1]>0)]
print('trace sign changes at tau^-1 (1/s):',ch, [c*100 for c in ch],'%/s')
