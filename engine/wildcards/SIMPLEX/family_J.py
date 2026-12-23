# Exact continuum J over the beta family (Miles / KTT Prop 2.8(a)), in the particle code's normalisation (log|det| = log Vol + log d!).
import mpmath as mp, sys
mp.mp.dps=25
def logmom(d,k,beta):
    a=mp.mpf(d)/2+beta+1; N=(d+1)*a-d; h=mp.mpf(k)/2
    return mp.loggamma(N+(d+1)*h)-mp.loggamma(N+d*h)+(d+1)*(mp.loggamma(a)-mp.loggamma(a+h))+sum(mp.loggamma(mp.mpf(i+k)/2)-mp.loggamma(mp.mpf(i)/2) for i in range(1,d+1))
def J(d,s,beta):
    m2=mp.mpf(d)/(d+2*beta+2)
    if s==0: el=mp.diff(lambda k: logmom(d,k,beta),0)
    else: el=logmom(d,s,beta)/s
    return el-mp.mpf(d)/2*mp.log(m2)
def sup(d,s):
    bs=mp.mpf(1)/d-(d+s)/2
    if bs<=-1: return J(d,s,mp.mpf(-1)+mp.mpf('1e-12')),'sphere'
    return J(d,s,bs),'beta*=%s'%mp.nstr(bs,6)
for d in (2,3):
  for s in (0,0.5,1,1.5):
    v,w=sup(d,s); print('d=%d s=%.1f J_family_sup=%s (%s) J_sphere=%s'%(d,s,mp.nstr(v,12),w,mp.nstr(J(d,s,mp.mpf(-1)+mp.mpf('1e-12')),12)))
