
import sys; sys.path.insert(0, sys.argv[1])
from pid import *
tau=float(sys.argv[2]); L=float(sys.argv[3]); N=int(sys.argv[4])
A,B,C=plant([1,1,20],[1,3,3,1],tau)
Ab,Bb,Q,S0=setup(A,B,C,tau)
kp=np.linspace(-2,L,N); ki=tau*np.geomspace(1e-4,L,N)
st=np.zeros((N,N),bool); J=np.full((N,N),np.inf)
for i,a in enumerate(kp):
    for j,b in enumerate(ki):
        K=phi([a,b,0.0],A,B,C,tau); AK=Ab-Bb@K
        st[i,j]=max(abs(np.linalg.eigvals(AK)))<1
# components
lab=np.zeros((N,N),int); c=0
for i in range(N):
    for j in range(N):
        if st[i,j] and not lab[i,j]:
            c+=1; stack=[(i,j)]; lab[i,j]=c
            while stack:
                x,y=stack.pop()
                for dx,dy in ((1,0),(-1,0),(0,1),(0,-1)):
                    u,v=x+dx,y+dy
                    if 0<=u<N and 0<=v<N and st[u,v] and not lab[u,v]: lab[u,v]=c; stack.append((u,v))
out={'tau':tau,'ncomp':c,'CB':float((C@B)[0,0])}
for k in range(1,c+1):
    idx=np.argwhere(lab==k); 
    out['comp%d'%k]={'n':len(idx),'kp':[float(kp[idx[:,0].min()]),float(kp[idx[:,0].max()])],'ki':[float(ki[idx[:,1].min()]),float(ki[idx[:,1].max()])]}
print(json.dumps(out))
