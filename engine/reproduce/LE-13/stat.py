
import sys; sys.path.insert(0, sys.argv[1])
from pid import *
tau=float(sys.argv[2]); num=[float(v) for v in sys.argv[3].split(',')]; x0=np.array([float(v) for v in sys.argv[4].split(',')])
A,B,C=plant(num,[1,3,3,1],tau); Ab,Bb,Q,S0=setup(A,B,C,tau)
f=lambda x: JK(phi(x,A,B,C,tau),Ab,Bb,Q,S0)[0]
def grad(x,h=1e-6):
    return np.array([(f(x+h*e)-f(x-h*e))/(2*h) for e in np.eye(3)])
def hess(x,h=1e-4):
    H=np.array([(grad(x+h*e)-grad(x-h*e))/(2*h) for e in np.eye(3)]).T; return (H+H.T)/2
x=x0.copy(); fx=f(x)
for it in range(200):
    g=grad(x); H=hess(x); w,V=np.linalg.eigh(H); w=np.maximum(abs(w),1e-8); p=-(V@((V.T@g)/w)); t=1.
    while t>1e-14:
        if f(x+t*p)<fx-1e-4*t*abs(g@p): break
        t/=2
    if t<=1e-14: break
    x=x+t*p; fx=f(x)
g=grad(x); H=hess(x)
K=phi(x,A,B,C,tau); Jv,GK,Sig=JK(K,Ab,Bb,Q,S0)
# FD check of grad_K formula
m=K.shape[1]; GKfd=np.array([[(JK(K+1e-6*np.eye(m)[j][None,:],Ab,Bb,Q,S0)[0]-JK(K-1e-6*np.eye(m)[j][None,:],Ab,Bb,Q,S0)[0])/2e-6 for j in range(m)]])
# Jacobian of phi, correct chain rule
Dphi=np.array([((phi(x+1e-6*e,A,B,C,tau)-phi(x-1e-6*e,A,B,C,tau))/2e-6).ravel() for e in np.eye(3)])  # 3 x m
chain=Dphi@GK.ravel()
# full-state optimum (inf) via value iteration on x-part only (z unpenalized): DARE for (A,B,C'C,R)
n=A.shape[0]; P=C.T@C
for _ in range(20000):
    Kx=np.linalg.solve(1+B.T@P@B,B.T@P@A); P=C.T@C+A.T@P@(A-B@Kx)
Jx=float(np.trace(P))
print(json.dumps({'tau':tau,'num':num,'Ktilde_star':x.tolist(),'J':Jv,'grad_Ktilde':g.tolist(),'hess_eigs':np.linalg.eigvalsh(H).tolist(),
 'rho':float(max(abs(np.linalg.eigvals(Ab-Bb@K)))),'K':K.ravel().tolist(),'gradK_formula':GK.ravel().tolist(),'gradK_fd':GKfd.ravel().tolist(),
 'gradK_norm':float(np.linalg.norm(GK)),'chain_Dphi_T_gradK':chain.tolist(),'Jx_fullstate_inf':Jx,'Kx_opt':Kx.ravel().tolist()}))
