import numpy as np
from scipy.integrate import cumulative_trapezoid
def k1(beta,n=400001,T=60):
    p=1/beta; phi=np.pi/(2*beta); c=np.cos(phi); s=np.sin(phi)
    t=np.sinh(np.linspace(-np.arcsinh(T/1e-3),np.arcsinh(T/1e-3),n))*1e-3
    r=np.exp(p*t); D=1+2*r*c+r*r
    HWy=2*(1+r*c)/D*np.exp(t)
    U=cumulative_trapezoid(HWy,t,initial=0)+2*np.exp(t[0])
    dWdr=-2*s*(D-r*(2*c+2*r))/D**2
    f=U*dWdr*p*r*np.exp(-t)
    I=np.trapezoid(f,t)
    return (-2/np.pi*I)/beta-2/beta**2
print(k1(1.0), 4*np.log(2)-4)
for b in [0.7,0.6,0.55,0.53,0.52,0.51,0.505,0.502,0.501]:
    print(b,k1(b),k1(b,n=1600001))
