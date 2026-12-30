# Code A: certify a non-global interior local minimum of J o phi (NeurIPS 2025, Sharma-Suttle-Sivaranjani, Thm 4.1 setting).
# numpy (double) for the box grid, mpmath (50 digits) for the key values. Usage: python3 -I cert_a.py
import json, numpy as np, mpmath as mp
mp.mp.dps=50
NUM=[-2,0,-45]; DEN=[1,3,3,1]; TAU=0.1          # G(s) = -(2 s^2 + 45)/(s+1)^3, ZOH step tau = 0.1
XC=[6.535139192362093, 0.5108702724312573, 1.3232995647032844]   # approximate interior local minimum (input; refined below)
XP=[-0.6, -0.001, -0.4]                                          # comparison point in the stabilising set
def mats(prec):
    n=len(DEN)-1
    if prec:
        Ac=mp.zeros(n,n)
        for i in range(n-1): Ac[i,i+1]=1
        for j in range(n): Ac[n-1,j]=-mp.mpf(DEN[n-j])
        M=mp.zeros(n+1,n+1)
        for i in range(n):
            for j in range(n): M[i,j]=Ac[i,j]
        M[n-1,n]=1
        E=mp.expm(M*mp.mpf(TAU)/1)  # exact ZOH: expm([[Ac,Bc],[0,0]] tau)
        A=E[0:n,0:n]; B=E[0:n,n]
        C=mp.matrix(1,n)
        for j,v in enumerate(NUM[::-1]): C[0,j]=v
        return A,B,C
    Ac=np.zeros((n,n)); Ac[:-1,1:]=np.eye(n-1); Ac[-1,:]=-np.array(DEN[1:][::-1],float)
    M=np.zeros((n+1,n+1)); M[:n,:n]=Ac; M[n-1,n]=1
    w,V=np.linalg.eig(M*TAU)  # not used for value; use scaling-squaring Taylor below
    X=M*TAU/2**10; E=np.eye(n+1); T=np.eye(n+1)
    for k in range(1,30): T=T@X/k; E=E+T
    for _ in range(10): E=E@E
    C=np.zeros((1,n)); C[0,:len(NUM)]=np.array(NUM[::-1],float)
    return E[:n,:n],E[:n,n:],C
def aug(A,B,C,prec):
    n=A.rows if prec else A.shape[0]
    if prec:
        Ab=mp.zeros(n+1,n+1); Bb=mp.zeros(n+1,1)
        for i in range(n):
            for j in range(n): Ab[i,j]=A[i,j]
            Bb[i,0]=B[i]
        for j in range(n): Ab[n,j]=C[0,j]
        Ab[n,n]=1
        return Ab,Bb
    Ab=np.block([[A,np.zeros((n,1))],[C,np.eye(1)]]); Bb=np.vstack([B,np.zeros((1,1))]); return Ab,Bb
def phi(x,A,B,C,prec):
    KP,KI,KD=[mp.mpf(v) for v in x] if prec else x
    n=A.rows if prec else A.shape[0]
    if prec:
        cb=sum(C[0,j]*B[j] for j in range(n)); FD=1/(1+KD*cb/mp.mpf(TAU))
        CA=C*A
        K=mp.matrix(1,n+1)
        for j in range(n): K[0,j]=FD*(KP*C[0,j]+KD*(CA[0,j]-C[0,j])/mp.mpf(TAU))
        K[0,n]=FD*KI; return K
    cb=(C@B)[0,0]; FD=1/(1+KD*cb/TAU)
    return FD*np.hstack([KP*C+KD*C@(A-np.eye(n))/TAU,[[KI]]])
def J(x,S,prec=False):
    A,B,C,Ab,Bb=S; K=phi(x,A,B,C,prec)
    if prec:
        m=Ab.rows; AK=Ab-Bb*K
        rho=max(abs(e) for e in mp.eig(AK)[0])
        Q=mp.zeros(m,m)
        for i in range(m-1):
            for j in range(m-1): Q[i,j]=C[0,i]*C[0,j]
        W=Q+K.T*K
        # P = AK^T P AK + W  as a linear system in vec(P)
        L=mp.eye(m*m)
        for i in range(m):
            for j in range(m):
                for k in range(m):
                    for l in range(m):
                        L[i*m+j,k*m+l]-=AK[k,i]*AK[l,j]
        w=mp.matrix([W[i,j] for i in range(m) for j in range(m)])
        p=mp.lu_solve(L,w)
        return sum(p[i*m+i] for i in range(m-1)), rho      # trace(P S0), S0 = diag(I_n, 0)
    m=Ab.shape[0]; AK=Ab-Bb@K
    rho=max(abs(np.linalg.eigvals(AK)))
    if rho>=1: return np.inf,rho
    Q=np.zeros((m,m)); Q[:m-1,:m-1]=C.T@C; W=Q+K.T@K
    P=np.linalg.solve(np.eye(m*m)-np.kron(AK.T,AK.T),W.reshape(-1)).reshape(m,m)
    return float(np.trace(P[:m-1,:m-1])),rho
Sd=mats(False); Sd=Sd+aug(*Sd,False)
Sp=mats(True); Sp=Sp+aug(*Sp,True)
f=lambda x: J(np.asarray(x,float),Sd)[0]
def grad(x,h=1e-6):
    x=np.asarray(x,float); return np.array([(f(x+h*e)-f(x-h*e))/(2*h) for e in np.eye(3)])
def hess(x,h=1e-4):
    H=np.array([(grad(x+h*e)-grad(x-h*e))/(2*h) for e in np.eye(3)]); return (H+H.T)/2
# refine centre by Newton
c=np.array(XC,float)
for _ in range(30):
    g=grad(c); H=hess(c); c=c-np.linalg.solve(H,g)
g=grad(c); H=hess(c); lam,V=np.linalg.eigh(H)
m=10.0                                   # target rise on the box faces
dl=np.sqrt(2*m/lam)                      # half-widths along Hessian eigenvectors
N=50
face_min=np.inf; face_arg=None; gmax=0; rhomax=0
u=np.linspace(-1,1,2*N+1)
for i in range(3):
    o=[k for k in range(3) if k!=i]
    for s in (-1,1):
        for a in u:
            for b in u:
                t=np.zeros(3); t[i]=s; t[o[0]]=a; t[o[1]]=b
                y=c+V@(dl*t); v,r=J(y,Sd); rhomax=max(rhomax,r)
                if v<face_min: face_min=v; face_arg=y.copy()
# gradient bound in eigen-coordinates over the box (coarse interior grid incl. faces), times 2
uu=np.linspace(-1,1,9); Gc=np.zeros(3)
for a in uu:
    for b in uu:
        for e in uu:
            y=c+V@(dl*np.array([a,b,e])); Gc=np.maximum(Gc,abs(V.T@grad(y))); rhomax=max(rhomax,J(y,Sd)[1])
Lb=2*Gc
grid_err=sum(Lb[k]*dl[k]/N for k in range(3))/1.0   # each in-face coordinate step dl/N, half-step distance; generous: full step, all 3 coords
Jc=f(c)
face_lower=face_min-grid_err
box_lower=Jc-sum(Lb*dl)                 # min over box >= J(c) - sum_k L_k * dl_k
# high precision at the key points
Jc_hp,rc_hp=J([mp.mpf(float(v)) for v in c],Sp,True)
Jf_hp,rf_hp=J([mp.mpf(float(v)) for v in face_arg],Sp,True)
Jp_hp,rp_hp=J(XP,Sp,True)
Jp_d,rp_d=J(np.array(XP),Sd)
out={'plant':'G(s) = -(2 s^2 + 45)/(s+1)^3','tau':TAU,'centre':c.tolist(),'grad_centre':g.tolist(),'hess_eigs':lam.tolist(),
 'half_widths_eig':dl.tolist(),'J_centre_double':Jc,'J_centre_50dig':mp.nstr(Jc_hp,25),'rho_centre_50dig':mp.nstr(rc_hp,20),
 'face_min_double':face_min,'face_min_point':face_arg.tolist(),'J_face_min_50dig':mp.nstr(Jf_hp,25),'grid_err_bound':grid_err,
 'face_lower_bound':face_lower,'rise_margin':face_lower-Jc,'rho_max_over_box_samples':rhomax,
 'box_lower_bound':box_lower,'Lip_bound_eig':Lb.tolist(),
 'p':XP,'J_p_double':Jp_d,'J_p_50dig':mp.nstr(Jp_hp,25),'rho_p_50dig':mp.nstr(rp_hp,20),'gap_box_lower_minus_Jp':box_lower-float(Jp_hp),
 'double_vs_50dig_centre':float(abs(Jc-Jc_hp)),'double_vs_50dig_p':float(abs(Jp_d-Jp_hp))}
ok_min = out['rise_margin']>0 and out['rise_margin']>100*max(out['double_vs_50dig_centre'],1e-12) and rhomax<1-1e-3
ok_gap = out['gap_box_lower_minus_Jp']>0 and 1-float(rp_hp)>1e-6
out['VERDICT']='REFUTED' if ok_min and ok_gap else 'UNDECIDED'
print(json.dumps(out,indent=1))
for k,v in [('J_centre',mp.nstr(Jc_hp,20)),('J_p',mp.nstr(Jp_hp,20)),('rise_margin',out['rise_margin']),('gap',out['gap_box_lower_minus_Jp']),('verdict',out['VERDICT'])]:
    print('PRED %s = %s'%(k,v))
