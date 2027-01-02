# LE-41: exact counterexample to Theorem 1(i) (p. 189) and Theorem 3(i) (p. 192) of
# Y. Liu, C. Lageman, B. D. O. Anderson, G. Shi, "An Arrow-Hurwicz-Uzawa type flow as least squares solver for
# network linear equations", Automatica 100 (2019) 187-193 (same statements as arXiv:1701.03908v1, Theorems 1 and 2).
# Journal numbering: flow (5), discrete-time algorithm (19). Integer / rational arithmetic only.
from fractions import Fraction as F
from itertools import combinations
N,m=3,2
edges=[(0,1),(0,2),(1,2)]                      # complete graph K3
L=[[0]*N for _ in range(N)]
for i,j in edges: L[i][i]+=1; L[j][j]+=1; L[i][j]-=1; L[j][i]-=1
h=[(1,0),(0,1),(1,1)]                          # rows of H; rank 2, N=3>m=2
z=[1,2,0]                                      # any z
def det2(a,b): return a[0]*b[1]-a[1]*b[0]
# --- hypothesis of Theorem 1(i) ---
# Spectrum of L(K3): 0 (eigenvector 1) and 3 with eigenspace {alpha : sum alpha = 0} (dim 2).
# Every eigenvector alpha for 3 is nonzero with sum 0, hence has at least 2 nonzero entries (over C as well),
# so I_alpha contains a pair {i,j}; span{h_i,h_j} = R^2 for every pair since det != 0.
print('rank H = 2:', any(det2(h[i],h[j])!=0 for i,j in combinations(range(3),2)))
print('all pairs independent (so span{h_i : i in I_alpha} = R^2 for every eigenvector alpha):', all(det2(h[i],h[j])!=0 for i,j in combinations(range(3),2)))
print('eigenvalue 0: alpha = c*1, I_alpha = V, span = R^2')
# check the spectrum claim: L - 3I has rank 1 and L*1 = 0
LmI=[[L[i][j]-(3 if i==j else 0) for j in range(N)] for i in range(N)]
print('L*1 =',[sum(r) for r in L],' rows of L-3I all equal (rank 1):', LmI[0]==LmI[1]==LmI[2])
# --- the oscillating mode ---
# b_i = c_i * h_i^perp with sum_i b_i = 0 : c = (1,-1,1), h^perp = (-h2, h1)
perp=[(-a[1],a[0]) for a in h]
# solve c1 p1 + c2 p2 + c3 p3 = 0: take c = (det(p2,p3), -det(p1,p3), det(p1,p2)) (cofactor vector)
c=[det2(perp[1],perp[2]), -det2(perp[0],perp[2]), det2(perp[0],perp[1])]
print('c =',c)
bvec=[(c[i]*perp[i][0],c[i]*perp[i][1]) for i in range(N)]
print('b =',bvec)
s=(sum(v[0] for v in bvec),sum(v[1] for v in bvec)); print('sum_i b_i =',s)
Lb=[(sum(L[i][j]*bvec[j][0] for j in range(N)),sum(L[i][j]*bvec[j][1] for j in range(N))) for i in range(N)]
print('(L kron I)b == 3b :', all(Lb[i]==(3*bvec[i][0],3*bvec[i][1]) for i in range(N)))
Hb=[ (h[i][0]*(h[i][0]*bvec[i][0]+h[i][1]*bvec[i][1]), h[i][1]*(h[i][0]*bvec[i][0]+h[i][1]*bvec[i][1])) for i in range(N)]
print('Htilde b == 0 :', all(v==(0,0) for v in Hb))
# Hence xhat(t)=cos(3t) b, vhat(t)=sin(3t) b solves the error system: xhat' = -3 sin(3t) b = -(L kron I) vhat - Htilde xhat, vhat' = 3 cos(3t) b = (L kron I) xhat.
# x(t) = 1 kron y* + cos(3t) b does not converge although the hypothesis of Theorem 1(i) holds.
print('Theorem 1(i) conclusion fails: x(t) = x* + cos(3t) b with b != 0 is a solution of the flow (5).')
# --- discrete-time algorithm (19), Theorem 3(i) ---
# On span{[b;0],[0;b]}: (I+eps M)[b;0] = [b; 3eps b], (I+eps M)[0;b] = [-3eps b; b]  => norm^2 multiplies by 1+9eps^2 each step.
for eps in (F(1,10),F(1,1000),F(1,10**6)):
    p,q=F(1),F(0)
    for k in range(5): p,q=p-3*eps*q, 3*eps*p+q
    print('eps =',eps,' |(p,q)|^2 after 5 steps =',p*p+q*q,' == (1+9eps^2)^5 :', p*p+q*q==(1+9*eps*eps)**5)
print('so for every eps > 0 the discrete iteration from xhat(0)=b, vhat(0)=0 diverges (ratio > 1 per step),')
print('while eps* of Theorem 3 is a minimum over eigenvalues with nonzero real part and is positive.')
# --- full-matrix cross-check: M (12x12 integers) and exact iteration of (I + eps M) ---
n2=N*m
LK=[[L[i//m][j//m] if i%m==j%m else 0 for j in range(n2)] for i in range(n2)]
Ht=[[0]*n2 for _ in range(n2)]
for i in range(N):
    for p in range(m):
        for q in range(m): Ht[i*m+p][i*m+q]=h[i][p]*h[i][q]
M=[[0]*(2*n2) for _ in range(2*n2)]
for i in range(n2):
    for j in range(n2):
        M[i][j]=-Ht[i][j]; M[i][n2+j]=-LK[i][j]; M[n2+i][j]=LK[i][j]
bflat=[v for pair in bvec for v in pair]
beta=[complex(v,0) for v in bflat]+[complex(0,-v) for v in bflat]   # [b; -i b]
Mb=[sum(M[i][j]*beta[j] for j in range(2*n2)) for i in range(2*n2)]
print('M beta == 3i beta (integer entries, exact):', all(Mb[i]==3j*beta[i] for i in range(2*n2)))
def mv(A,x): return [sum(A[i][j]*x[j] for j in range(len(x))) for i in range(len(x))]
for eps in (F(1,10),F(1,1000)):
    u=[F(v) for v in bflat]+[F(0)]*n2
    nrm0=sum(v*v for v in u)
    for k in range(20):
        Mu=mv(M,u); u=[u[i]+eps*Mu[i] for i in range(2*n2)]
    print('eps =',eps,' full iteration: |u_20|^2/|u_0|^2 == (1+9eps^2)^20 :', sum(v*v for v in u)/nrm0==(1+9*eps*eps)**20)
assert all(det2(h[i],h[j])!=0 for i,j in combinations(range(3),2))
assert LmI[0]==LmI[1]==LmI[2] and s==(0,0) and all(v==(0,0) for v in Hb)
assert all(Lb[i]==(3*bvec[i][0],3*bvec[i][1]) for i in range(N))
assert all(Mb[i]==3j*beta[i] for i in range(2*n2))
print('ALL PASS')
