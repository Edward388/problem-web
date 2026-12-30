# General planar periodic strip network (any lattice): geometry in lattice coordinates (exact Fractions; crossings are affine-invariant),
# stiffness uses real lengths. Code S1 generalised (used for p6mm). Phases: theta = (k.a1, k.a2).
import numpy as np, math
from fractions import Fraction as F
s3=np.sqrt(3.0)
A6=np.array([[1.0,0.0],[0.5,s3/2]])   # rows a1, a2
def orbit6(n,m):
    S=set(); v=(n,m)
    for _ in range(6):
        S.add(v); S.add((v[1],v[0])); v=(-v[1],v[0]+v[1])
    out=[]
    for u in sorted(S):
        if (-u[0],-u[1]) not in out: out.append(u)
    return out
def build(orbW, A, orbit, bridges=False):
    segs=[(v,g) for r,g in orbW.items() if g>0 for v in orbit(*r)]
    R=2*max(max(abs(v[0]),abs(v[1])) for v,_ in segs)+1
    allsegs=[((qx,qy),v) for qx in range(-R,R+1) for qy in range(-R,R+1) for v,_ in segs]
    classes={(F(0),F(0)):0}; pieces=[]
    for v,g in segs:
        ts={F(0),F(1)}; L=float(np.linalg.norm(np.array(v)@A))
        if not bridges:
            n=math.gcd(abs(v[0]),abs(v[1]))
            for j in range(1,n): ts.add(F(j,n))
            for q,u in allsegs:
                det=v[0]*(-u[1])-v[1]*(-u[0])
                if det==0: continue
                t=F(q[0]*(-u[1])-q[1]*(-u[0]),det); s=F(v[0]*q[1]-v[1]*q[0],det)
                if 0<t<1 and 0<=s<=1: ts.add(t)
        ts=sorted(ts); pts=[(t*v[0],t*v[1]) for t in ts]
        def vid(P):
            cx,cy=P[0].__floor__(),P[1].__floor__(); fr=(P[0]-cx,P[1]-cy)
            if fr not in classes: classes[fr]=len(classes)
            return classes[fr],(cx,cy)
        for a,b,ta,tb in zip(pts[:-1],pts[1:],ts[:-1],ts[1:]):
            ia,ca=vid(a); ib,cb=vid(b); pieces.append((ia,ca,ib,cb,g/(L*float(tb-ta))))
    return len(classes),pieces,classes
def band(nC,pieces,th):
    th=np.atleast_2d(th); m=len(th)
    K=np.zeros((m,nC,nC),complex)
    for ia,ca,ib,cb,s in pieces:
        ph=np.exp(1j*(th@np.array([cb[0]-ca[0],cb[1]-ca[1]],float)))
        K[:,ia,ia]+=s; K[:,ib,ib]+=s; K[:,ia,ib]-=s*ph; K[:,ib,ia]-=s*np.conj(ph)
    if nC==1: return K[:,0,0].real
    X=np.linalg.solve(K[:,1:,1:],K[:,1:,0][...,None])[...,0]
    return (K[:,0,0]-np.einsum('mi,mi->m',K[:,0,1:],X)).real
# p6mm IBZ: Gamma, M=(0,2pi/sqrt3), K=(2pi/3,2pi/sqrt3) in real k; returns theta-coords
Mp=np.array([0,2*np.pi/s3]); Kp=np.array([2*np.pi/3,2*np.pi/s3])
def ibz6(n):
    P=[];onb=[]
    for i in range(n+1):
        for j in range(n+1-i):
            P.append(i/n*Mp+j/n*Kp); onb.append(i==0 or j==0 or i+j==n)
    P=np.array(P); return P@A6.T, np.array(onb), P
def edges6(n):
    t=np.linspace(0,1,n)[:,None]
    P=np.vstack([t*Mp,t*Kp,Mp+t*(Kp-Mp)]); return P@A6.T
