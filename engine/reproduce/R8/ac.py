# R8: numerical runs of the angle operator Phi_alpha (rational alpha/pi only).
#
# Notes:
# - Bodies are given by their support function h sampled at N = 4096 equally spaced
#   normal angles. One step computes the isoptic points from h(phi -+ beta), takes the
#   support function of their convex hull, and keeps max(H, h) (K is inside Phi K).
#   Each iterate is rescaled to max h = 1 (the ratio below is scale invariant).
# - Grid snapping: beta = (pi - alpha)/2 is rounded to a multiple of 2 pi / N, so every
#   run is at a RATIONAL alpha/pi (denominator dividing 4096), including the last alpha
#   in the list. These runs are evidence for the rational case only; they say nothing
#   about irrational alpha/pi, where the theorem of R8 applies.
# - The printed number is rho_c = max(h_c)/min(h_c) at the Steiner point c of the sampled
#   support function. This is an upper bound for rho* (the minimum over all centres),
#   not rho* itself.
# - Units: angles in radians; lengths in units of the current circumradius bound (max h = 1).
# - Not part of the proof of R8. Requires Python 3 and numpy; runs in a few seconds.
import numpy as np
N=4096
phi=np.linspace(0,2*np.pi,N,endpoint=False)
U=np.stack([np.cos(phi),np.sin(phi)],1)
def step(h,beta):
    s=int(round(beta/(2*np.pi)*N))  # beta must be grid multiple
    hp=np.roll(h,-s); hm=np.roll(h,s)
    A=(hp+hm)/(2*np.cos(beta)); B=(hp-hm)/(2*np.sin(beta))
    X=A[:,None]*U+B[:,None]*np.stack([-np.sin(phi),np.cos(phi)],1)
    H=np.max(X@U.T,axis=0)   # support of conv of isoptic points
    return np.maximum(H,h)
def ratio(h):
    c=np.array([np.mean(h*np.cos(phi)),np.mean(h*np.sin(phi))])*2  # Steiner point
    hc=h-(U@c)
    return hc.max()/hc.min()
square=np.abs(np.cos(phi))+np.abs(np.sin(phi))
tri=np.max(np.stack([np.cos(phi-a) for a in [0,2*np.pi/3,4*np.pi/3]]),0)
for name,h0 in [('square',square),('triangle',tri)]:
  for alpha in [np.pi/2, np.pi/3, np.pi/5, 2*np.pi/3, np.pi*(1-2*0.1234567)]:
    beta=(np.pi-alpha)/2
    beta=round(beta/(2*np.pi)*N)*2*np.pi/N
    h=h0.copy(); out=[]
    for n in range(61):
        if n in (0,1,2,5,10,20,40,60): out.append('%d:%.5f'%(n,ratio(h)))
        h=step(h,beta); h=h/h.max()
    print(name,'alpha/pi=%.4f'%(1-2*beta/np.pi),' '.join(out))
