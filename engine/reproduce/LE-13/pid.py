
import numpy as np, sys, json
def expm(M):
    s=max(0,int(np.ceil(np.log2(max(np.linalg.norm(M,1),1e-16))))+4)
    X=M/2**s; E=np.eye(len(M)); T=np.eye(len(M))
    for k in range(1,25): T=T@X/k; E=E+T
    for _ in range(s): E=E@E
    return E
def plant(num,den,tau):
    # controllable canonical; den monic degree n
    n=len(den)-1
    Ac=np.zeros((n,n)); Ac[:-1,1:]=np.eye(n-1); Ac[-1,:]=-np.array(den[1:][::-1])
    Bc=np.zeros((n,1)); Bc[-1,0]=1
    numf=np.zeros(n); numf[:len(num)]=num[::-1]  # coefficients ascending
    Cc=numf.reshape(1,n)
    M=np.zeros((n+1,n+1)); M[:n,:n]=Ac; M[:n,n:]=Bc
    E=expm(M*tau)
    return E[:n,:n],E[:n,n:],Cc
def setup(A,B,C,tau):
    n=A.shape[0]
    Ab=np.block([[A,np.zeros((n,1))],[C,np.eye(1)]]); Bb=np.vstack([B,np.zeros((1,1))])
    Q=np.zeros((n+1,n+1)); Q[:n,:n]=C.T@C
    S0=np.zeros((n+1,n+1)); S0[:n,:n]=np.eye(n)
    return Ab,Bb,Q,S0
def phi(kt,A,B,C,tau):
    KP,KI,KD=kt; n=A.shape[0]
    FD=1.0/(1+KD*(C@B)[0,0]/tau)
    return FD*np.hstack([KP*C+KD*C@(A-np.eye(n))/tau, [[KI]]])
def JK(K,Ab,Bb,Q,S0,R=1.0):
    AK=Ab-Bb@K
    if max(abs(np.linalg.eigvals(AK)))>=1-1e-9: return np.inf,None,None
    m=len(AK); W=Q+R*K.T@K
    P=np.linalg.solve(np.eye(m*m)-np.kron(AK.T,AK.T),W.reshape(-1)).reshape(m,m)
    Sig=np.linalg.solve(np.eye(m*m)-np.kron(AK,AK),S0.reshape(-1)).reshape(m,m)
    E=(R+Bb.T@P@Bb)@K-Bb.T@P@Ab
    return float(np.trace(P@S0)),2*E@Sig,Sig
