# Sanity check for the second adviser review of H-BAND-TOP' (ADVISER.md Sec. 3).
# Plane waves (|m|,|n| <= 7, 225 waves) for -Delta + V on R^2 / Z^2 with V a random pmm-symmetric
# cosine polynomial (V = sum a_mn cos(2 pi m x) cos(2 pi n y), m, n <= 4; amplitudes 5, 30 or 120),
# lowest Bloch eigenvalue on a 13 x 13 grid of the pmm IBZ [0, pi]^2. Prints (group, lambda_1(M), max, argmax).
# Three p2 controls (even, non-pmm V) follow. Run: python3 -I pmm_corner.py 1

import numpy as np, sys
rng=np.random.default_rng(int(sys.argv[1]))
K=4  # Fourier modes of V up to K
G=7  # plane-wave cutoff |m|,|n|<=G
ms=np.arange(-G,G+1); MM,NN=np.meshgrid(ms,ms,indexing='ij'); MM=MM.ravel(); NN=NN.ravel()
def run(Vhat):
    D=MM[:,None]-MM[None,:]; E=NN[:,None]-NN[None,:]
    ok=(abs(D)<=K)&(abs(E)<=K)
    H0=np.where(ok,Vhat[np.clip(D+K,0,2*K),np.clip(E+K,0,2*K)],0.0)
    def lam(k1,k2):
        H=H0+np.diag((2*np.pi*MM+k1)**2+(2*np.pi*NN+k2)**2)
        return np.linalg.eigvalsh(H)[0]
    ks=np.linspace(0,np.pi,13)
    L=np.array([[lam(a,b) for b in ks] for a in ks])
    i,j=np.unravel_index(L.argmax(),L.shape)
    return L[-1,-1], L.max(), (ks[i],ks[j])
res=[]
for t in range(6):
    A=rng.normal(size=(K+1,K+1))*rng.choice([5,30,120])
    # pmm: V=sum a_mn cos(2pi m x) cos(2pi n y)  -> Fourier coeffs Vhat[m,n]=a_|m||n|/4 (with factors)
    Vh=np.zeros((2*K+1,2*K+1))
    for m in range(-K,K+1):
        for n in range(-K,K+1):
            f=(1 if m==0 else 0.5)*(1 if n==0 else 0.5)
            Vh[m+K,n+K]=A[abs(m),abs(n)]*f
    a,b,c=run(Vh); res.append(('pmm',round(a,6),round(b,6),c))
for t in range(3):
    Vh=rng.normal(size=(2*K+1,2*K+1))*30
    Vh=(Vh+Vh[::-1,::-1])/2  # real V needs Vhat(-g)=conj; real symmetric coeffs => even V (p2)
    a,b,c=run(Vh); res.append(('p2',round(a,6),round(b,6),c))
for r in res: print(r)
