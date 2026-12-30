# arXiv:2510.02140v1 (Wafi, de Oliveira, Sontag), Theorem 2: exact rational checks.
# Problem 1: xdot = a x + u, u = -k x, k = k2 k1 (kappa = 1 here), J(k) = (q + r k^2)/(2(k - a)), k > a.
# Gradient flow (11): k1' = -J'(k) k2, k2' = -J'(k) k1.  ||grad L||^2 = J'(k)^2 (k1^2 + k2^2).
# d = (k1 + k2)^2,  c = (k1^2 - k2^2)^2 (kappa = 1: C = k1^2 - k2^2, c = 2 C^2 - C^2).
from fractions import Fraction as F
def J(k,a,q,r): return (q+r*k*k)/(2*(k-a))
def dJ(k,a,q,r): return (r*k*k-2*a*r*k-q)/(2*(a-k)**2)      # eq. (10)
print('=== Part 1 (invariance of K_gamma) ===')
a,q,r=F(1),F(3),F(1); kst=F(3)    # k* = a + sqrt(a^2 + q/r) = 1 + 2 = 3
assert dJ(kst,a,q,r)==0
g=F(16); print('gamma =',g,'> max(0,4a) =',max(0,4*a))
k1sq=F(5)   # k1 = k2 = sqrt(5): k = 5, d = 4k = 20
k0=k1sq; d0=4*k0; print('initial k =',k0,' d =',d0,' in K_gamma:',d0>=g and k0>a)
# balanced initial data stay balanced (the flow is symmetric under k1 <-> k2 and solutions are unique);
# then k = k1^2 obeys k' = -2 J'(k) k, with J'(k) = (k-3)(k+1)/(2(k-1)^2) > 0 on (3, 5]; so k decreases to the only
# equilibrium k* = 3 in [3, 5], and d = 4k -> 12 < gamma.
print('J\'(k) factorisation check at k=5:',dJ(F(5),a,q,r),'=',F((5-3)*(5+1),2*(5-1)**2))
print('limit d = 4 k* =',4*kst,'< gamma :',4*kst<g)
# explicit time-stepping illustration (not needed for the proof): RK4 on k' = -2 J'(k) k
def f(k): return -2*float(dJ(F(k),a,q,r))*k if False else -2*((k*k-2*k-3)/(2*(1-k)**2))*k
k=5.0; t=0.0; h=1e-3; tcross=None
while t<40:
    s1=f(k); s2=f(k+h*s1/2); s3=f(k+h*s2/2); s4=f(k+h*s3); k+=h*(s1+2*s2+2*s3+s4)/6; t+=h
    if tcross is None and 4*k<16: tcross=t
print('RK4 illustration: d(t) first < 16 at t ~',tcross,' ; k(40) =',k,' d(40) =',4*k)
print('=== Part 2 (gPL constant mu_gamma, case a >= 0) ===')
k1,k2=F(100),F(1,2); k=k1*k2; c=(k1*k1-k2*k2)**2; d=(k1+k2)**2
print('point k1 =',k1,' k2 =',k2,' k =',k,' d =',d,'>= gamma:',d>=g)
lhs=dJ(k,a,q,r)**2*(k1*k1+k2*k2)          # ||grad L||^2
gap=J(k,a,q,r)-J(kst,a,q,r)
ratio=lhs/gap
mu2=(r*r/16)*(4*c+g*g)/(g-4*a)**2         # mu_gamma(c,gamma)^2 for a >= 0
print('||grad||^2/(L-L*) =',float(ratio),'; claimed mu_gamma =',float(mu2)**0.5)
print('gPL with mu_gamma fails (ratio^2 < mu^2, exact):',ratio*ratio<mu2)
# balanced example where it fails with c = 0: gamma close to 4a
g2=F(41,10); k1=k2=F(10); k=k1*k2; c=F(0)
ratio=dJ(k,a,q,r)**2*(k1*k1+k2*k2)/(J(k,a,q,r)-J(kst,a,q,r)); mu2=(r*r/16)*(4*c+g2*g2)/(g2-4*a)**2
print('balanced: gamma =',g2,' k =',k,' d =',(k1+k2)**2,' ratio =',float(ratio),' claimed mu =',float(mu2)**0.5,' fails:',ratio*ratio<mu2)
