# Exact rational check of the links in the proof of Theorem 3, arXiv:2611.31804v1 (Babazadeh, Nov 2026),
# scalar single-mode instance: n_x = n_u = 1, N = 2 agents (one edge of weight lam/2, Laplacian eigenvalues 0 and lam),
# A = a = 0 (so the sign convention of eq. (7), A_i + B_i K or A_i - B_i K, does not matter), Sigma = 1.
# All quantities are rational; square roots are avoided by comparing squares. Run: python3 -I cert_a.py b q r M k gamma
from fractions import Fraction as F
import sys
b,q,r,M,k,g=(F(s) for s in sys.argv[1:7]); lam=F(2); c=F(10)**6
def mode(k):
    al2=g*(lam*b*k)**2; assert al2<1
    x=1/(1-al2); p=(q+r*k*k)*x
    G=(r+g*lam*lam*b*b*p)*k          # (8) with A_i = 0
    return p,x,G
# a = 0: J(k) = (q + r k^2)/(1 - g lam^2 b^2 k^2) >= q with equality iff k = 0, so K* = 0, J* = q, X* = 1.
Js,xs,Gs=mode(F(0)); p,x,G=mode(k); s=c/(c-2)
def show(name,val): print(name,'=',float(val),' (exact '+str(val)+')' if len(str(val))<80 else '')
print('J* =',float(Js),' J(K) =',float(p),' ; hypothesis J(K) <= M J* :',p<=M*Js)
lhs21=M**5*(g*lam*b/(r*q**5))*s**7*Js**7
print('(21) LHS =',float(lhs21),' sup of RHS over mu = lambda_min(R)/4 =',float(r/4),' ; (21) satisfiable:',lhs21<r/4)
print('Assumption 3: one disagreement mode, lambda_N - lambda_2 = 0 : holds for every c > 2 (c = 10^6 used)')
print('step after (23) "|G| <= max|P|":  |G| =',float(abs(G)),'  P =',float(p),'  holds:',abs(G)<=p)
dX=x-xs
# (24) squared: dX^2 <= (2 sqrt(g) lam b X* P^{3/2} / q^{3/2})^2 |k|^2
rhs24sq=4*g*lam**2*b**2*xs**2*p**3/q**3*k*k
print('(24) |X*-X|^2 =',float(dX*dX),'  bound^2 =',float(rhs24sq),'  holds:',dX*dX<=rhs24sq)
print('(25) |K-K*|^2 =',float(k*k),'  bound^2 (J-J*)/lambda_min(R) =',float((p-Js)/r),'  holds:',k*k<=(p-Js)/r)
X2=(G*dX)**2
rhs28=(4*g*lam**2*b**2*Js**2/(r*q**5))*s**7*p**5*(p-Js)
print('(28) ||X(K,K*)||_F^2 =',float(X2),'  RHS of (28) =',float(rhs28),'  holds:',X2<=rhs28,'  ratio =',float(X2/rhs28))
grad=2*G*x
print('(22): (J-J*)/||grad||^2 =',float((p-Js)/grad**2),' ; every admissible mu exceeds 1/lambda_min(R) =',float(1/r),' ; (22) holds for all admissible mu:',(p-Js)/grad**2<=1/r)
