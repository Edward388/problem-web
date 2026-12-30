# Static (heavy-node) limit of planar p4mm strip networks: exact geometry (Fractions), crossings as massless junctions,
# band = Schur (Kron) complement of the Bloch stiffness matrix onto the single lattice-node class. Code S1.
import numpy as np, itertools
from fractions import Fraction as F
def orbit(a,b,grp='p4mm'):
    S=set()
    for x,y in ((a,b),(b,a)):
        for sx in (1,-1):
            for sy in (1,-1): S.add((sx*x,sy*y))
    reps=[]
    for v in sorted(S):
        if (-v[0],-v[1]) not in reps: reps.append(v)
    return reps   # one of each +-v pair
def build(orbW, bridges=False):
    """orbW: dict hop-rep -> conductance g. returns (nJ, pieces) pieces: (classA, cellA, classB, cellB, stiffness)"""
    segs=[]
    for r,g in orbW.items():
        if g<=0: continue
        for v in orbit(*r): segs.append((v,g))
    R=2*max(max(abs(v[0]),abs(v[1])) for v,_ in segs)+1  # q up to |v|+|u| (fixed after S2 cross-check)
    allsegs=[((qx,qy),v) for qx in range(-R,R+1) for qy in range(-R,R+1) for v,_ in segs]
    classes={(F(0),F(0)):0}
    pieces=[]
    for v,g in segs:
        ts={F(0),F(1)}
        L=np.hypot(*v)
        # node passages
        import math
        n=math.gcd(abs(int(v[0])),abs(int(v[1])))
        if not bridges:
            for j in range(1,n): ts.add(F(j,n))
            for q,u in allsegs:
                det=v[0]*(-u[1])-v[1]*(-u[0])   # solve t v - s u = q
                if det==0: continue
                t=F(q[0]*(-u[1])-q[1]*(-u[0]),det); s=F(v[0]*q[1]-v[1]*q[0],det)
                if 0<t<1 and 0<=s<=1: ts.add(t)
        ts=sorted(ts)
        pts=[(t*v[0],t*v[1]) for t in ts]
        def vid(P):
            cx,cy=P[0].__floor__(),P[1].__floor__(); fr=(P[0]-cx,P[1]-cy)
            if fr not in classes: classes[fr]=len(classes)
            return classes[fr],(cx,cy)
        for a,b,ta,tb in zip(pts[:-1],pts[1:],ts[:-1],ts[1:]):
            ia,ca=vid(a); ib,cb=vid(b)
            pieces.append((ia,ca,ib,cb,g/(L*float(tb-ta))))
    return len(classes),pieces,classes
def band(nC,pieces,ks):
    """ks: (m,2). returns Schur-complement band (lowest eigenvalue with node mass 1, junction mass 0)."""
    ks=np.atleast_2d(ks); m=len(ks)
    K=np.zeros((m,nC,nC),complex)
    for ia,ca,ib,cb,s in pieces:
        ph=np.exp(1j*(ks@np.array([cb[0]-ca[0],cb[1]-ca[1]],float)))
        K[:,ia,ia]+=s; K[:,ib,ib]+=s
        K[:,ia,ib]-=s*ph; K[:,ib,ia]-=s*np.conj(ph)
    if nC==1: return K[:,0,0].real
    KNN=K[:,0,0]; KNJ=K[:,0,1:]; KJJ=K[:,1:,1:]
    X=np.linalg.solve(KJJ,KNJ.conj()[...,None])[...,0]
    return (KNN-np.einsum('mi,mi->m',KNJ,X)).real
def ibz(M):
    P=np.array([(np.pi*i/M,np.pi*j/M) for i in range(M+1) for j in range(i+1)])
    onb=np.isclose(P[:,1],0)|np.isclose(P[:,1],P[:,0])|np.isclose(P[:,0],np.pi)
    return P,onb
def edges(M):
    s=np.linspace(0,np.pi,M)
    return np.vstack([np.c_[s,0*s],np.c_[s,s],np.c_[np.pi+0*s,s]])
def dist(k):
    return min(k[1],(k[0]-k[1])/np.sqrt(2),np.pi-k[0])
