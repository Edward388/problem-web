import sys; sys.path.insert(0,sys.argv[1])
import numpy as np, net4
from scipy.optimize import minimize
W={(1,1):0.282,(2,0):0.3117,(2,1):0.0113,(2,2):0.0213,(3,2):0.0197,(3,3):0.3262,(4,0):0.284}
# discrete band normalisation check: bridges network must reproduce sum_v w (1-cos) (strip stiffness g/L, so g = w*L*2 because
# discrete formula counts each +-v pair twice): use g = 2 w |v|
G={r:2*w*np.hypot(*r) for r,w in W.items()}
for br in (True,False):
    nC,pc,cl=net4.build(G,bridges=br)
    P,onb=net4.ibz(60); e=net4.band(nC,pc,P)
    ki=P[~onb][e[~onb].argmax()]
    f=lambda k:-net4.band(nC,pc,np.array([k]))[0]
    r=minimize(f,ki,method='Nelder-Mead',options={'xatol':1e-10,'fatol':1e-13})
    eb=net4.band(nC,pc,net4.edges(4001)).max()
    print("bridges" if br else "planar ", "classes",nC,"pieces",len(pc),"interior max",-r.fun,"at/pi",(r.x/np.pi).round(4).tolist(),
          "dist/pi",round(net4.dist(r.x)/np.pi,4),"S_G max",eb,"relD",(-r.fun-eb)/(max(-r.fun,eb)-e.min()))
