# Code B (independent of cert_a.py): different discretisation formula, different control-law derivation,
# different cost method (doubling sum of the state covariance), derivative-free (Nelder-Mead) search. mpmath only.
# Usage: python3 cert_b.py
import json, mpmath as mp
mp.mp.dps=40
TAU=mp.mpf(1)/10
# plant G(s) = -(2 s^2 + 45)/(s+1)^3 in controllable canonical form: x' = Ac x + Bc u, y = Cc x
Ac=mp.matrix([[0,1,0],[0,0,1],[-1,-3,-3]]); Bc=mp.matrix([[0],[0],[1]]); Cc=mp.matrix([[-45,0,-2]])
Ad=mp.expm(Ac*TAU)
Bd=mp.inverse(Ac)*(Ad-mp.eye(3))*Bc          # ZOH input matrix, Ac invertible
C=Cc
def closed_loop(KP,KI,KD):
    # derivative term (y_{t+1}-y_t)/tau with y_{t+1} = C(Ad x + Bd u); u solves
    # u = -(KP C x + KI z + KD (C Ad x + C Bd u - C x)/tau)
    cb=(C*Bd)[0,0]; s=1+KD*cb/TAU
    kx=(KP*C+KD*(C*Ad-C)/TAU)/s; kz=KI/s     # u = -kx x - kz z
    F=mp.zeros(4,4)
    for i in range(3):
        for j in range(3): F[i,j]=Ad[i,j]-Bd[i,0]*kx[0,j]
        F[i,3]=-Bd[i,0]*kz
    for j in range(3): F[3,j]=C[0,j]     # z_{t+1} = z_t + y_t
    F[3,3]=1
    Kfull=mp.matrix(1,4)
    for j in range(3): Kfull[0,j]=kx[0,j]
    Kfull[0,3]=kz
    return F,Kfull
def cost(x):
    KP,KI,KD=[mp.mpf(v) for v in x]
    F,K=closed_loop(KP,KI,KD)
    rho=max(abs(e) for e in mp.eig(F)[0])
    if rho>=1: return mp.inf,rho
    # Sigma = sum_t F^t S0 F^t^T by doubling: Sigma_{2k} = Sigma_k + F_k Sigma_k F_k^T, F_{2k}=F_k^2
    S=mp.zeros(4,4)
    for i in range(3): S[i,i]=1
    Fk=F
    for it in range(200):
        Snew=S+Fk*S*Fk.T; Fk=Fk*Fk
        if mp.mnorm(Snew-S,1)<mp.mpf(10)**(-30)*mp.mnorm(Snew,1): S=Snew; break
        S=Snew
    Q=mp.zeros(4,4)
    for i in range(3):
        for j in range(3): Q[i,j]=C[0,i]*C[0,j]
    W=Q+K.T*K                                   # R = 1
    return sum(W[i,j]*S[j,i] for i in range(4) for j in range(4)), rho
def nm(f,x0,step,it=300):
    P=[list(map(mp.mpf,x0))]
    for k in range(3):
        q=list(P[0]); q[k]+=step[k]; P.append(q)
    Fv=[f(p) for p in P]
    for _ in range(it):
        o=sorted(range(4),key=lambda i:Fv[i]); P=[P[i] for i in o]; Fv=[Fv[i] for i in o]
        c=[sum(P[i][k] for i in range(3))/3 for k in range(3)]
        r=[2*c[k]-P[3][k] for k in range(3)]; fr=f(r)
        if fr<Fv[0]:
            e=[3*c[k]-2*P[3][k] for k in range(3)]; fe=f(e)
            P[3],Fv[3]=(e,fe) if fe<fr else (r,fr)
        elif fr<Fv[2]: P[3],Fv[3]=r,fr
        else:
            k_=[(c[k]+P[3][k])/2 for k in range(3)]; fk=f(k_)
            if fk<Fv[3]: P[3],Fv[3]=k_,fk
            else:
                for i in range(1,4):
                    P[i]=[(P[0][k]+P[i][k])/2 for k in range(3)]; Fv[i]=f(P[i])
    i=min(range(4),key=lambda i:Fv[i]); return P[i],Fv[i]
mp.mp.dps=20
f20=lambda x: cost(x)[0]
xs,Js=nm(f20,[6.3,0.45,1.30],[0.2,0.05,0.03],250)   # derivative-free, started away from code A's point
mp.mp.dps=40
Jc,rc=cost(xs)
# local-minimum test, derivative-free: J at the 26 neighbours on a small cube around xs exceeds J(xs)
h=[mp.mpf('0.02'),mp.mpf('0.01'),mp.mpf('0.002')]
nb=[]
for a in (-1,0,1):
    for b in (-1,0,1):
        for c_ in (-1,0,1):
            if (a,b,c_)==(0,0,0): continue
            nb.append(cost([xs[0]+a*h[0],xs[1]+b*h[1],xs[2]+c_*h[2]])[0]-Jc)
p=['-0.6','-0.001','-0.4']; Jp,rp=cost(p)
ki_seq=[(k,mp.nstr(cost(['-0.6',k,'-0.4'])[0],15)) for k in ['-0.01','-0.001','-0.0001','-0.00001']]
out={'nm_point':[mp.nstr(v,12) for v in xs],'J_nm':mp.nstr(Jc,25),'rho':mp.nstr(rc,15),
 'min_rise_26_neighbours':mp.nstr(min(nb),10),'max_rise':mp.nstr(max(nb),10),
 'p':p,'J_p':mp.nstr(Jp,25),'rho_p':mp.nstr(rp,15),'J_along_KI_to_0minus':ki_seq}
out['VERDICT']='REFUTED' if (min(nb)>0 and Jp<Jc and rp<1-mp.mpf('1e-6') and rc<1) else 'UNDECIDED'
print(json.dumps(out,indent=1))
print('PRED J_centre = %s'%mp.nstr(Jc,20)); print('PRED J_p = %s'%mp.nstr(Jp,20)); print('PRED verdict = %s'%out['VERDICT'])
