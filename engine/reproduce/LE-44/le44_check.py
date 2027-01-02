"""LE-44: Y. Chen and L. Zhao, arXiv:2603.16182v1.
Exact checks (Fractions) of (a) the stated identity (||M^-1||)^-1 = min_i sum_j |m_ij|,
(b) Theorem 3 read with that identity, (c) Example 2 against Theorem 3 with the true induced infinity-norm.
Run: python3 -I le44_check.py (needs numpy, used only for a floating-point cross-check)"""
from fractions import Fraction as Fr
import numpy as np

def mat(rows): return [[Fr(x) for x in r] for r in rows]
def mul(X,Y): return [[sum(X[i][k]*Y[k][j] for k in range(len(Y))) for j in range(len(Y[0]))] for i in range(len(X))]
def sub(X,Y): return [[X[i][j]-Y[i][j] for j in range(len(X[0]))] for i in range(len(X))]
def add(X,Y): return [[X[i][j]+Y[i][j] for j in range(len(X[0]))] for i in range(len(X))]
def scal(c,X): return [[c*x for x in r] for r in X]
def inf_norm(X): return max(sum(abs(x) for x in r) for r in X)
def min_row(X): return min(sum(abs(x) for x in r) for r in X)
def inv2(X):
    a,b=X[0]; c,d=X[1]; det=a*d-b*c
    return None if det==0 else [[d/det,-b/det],[-c/det,a/det]]
def charpoly(M):
    # Faddeev-LeVerrier, exact; returns [1,c1,...,cn] of det(lambda I - M)
    n=len(M); I=[[Fr(int(i==j)) for j in range(n)] for i in range(n)]
    c=[Fr(1)]; Mk=[[Fr(0)]*n for _ in range(n)]
    for k in range(1,n+1):
        Mk=add(mul(M,Mk), scal(c[-1],I)) if k>1 else I
        AM=mul(M,Mk); ck=-sum(AM[i][i] for i in range(n))/k; c.append(ck)
    return c
def hurwitz(c):
    # Routh array with exact arithmetic; returns True iff all roots in open LHP (no zero pivots handled -> report)
    n=len(c)-1
    r0=c[0::2]; r1=c[1::2]+[Fr(0)]*(len(c[0::2])-len(c[1::2]))
    first=[r0[0],r1[0]]; rows=[r0,r1]
    for _ in range(n-1):
        a,b=rows[-2],rows[-1]
        if b[0]==0: return None
        new=[(b[0]*a[j+1]-a[0]*b[j+1])/b[0] for j in range(len(a)-1)]+[Fr(0)]
        rows.append(new); first.append(new[0])
    return all(x>0 for x in first[:n+1])

A=mat([[0,1],[-1,0]]); B=mat([[1],[1]])
def BK(K): return mul(B,mat([K]))

print("(a) identity check")
M1=mat([[1,1],[1,1]]); print("  M=[[1,1],[1,1]]: min row sum =",min_row(M1),", M singular (det 0) so (||M^-1||)^-1 = 0")
M2=mat([[1,2],[2,1]]); print("  M=[[1,2],[2,1]]: min row sum =",min_row(M2),", (||M^-1||_inf)^-1 =",1/inf_norm(inv2(M2)))

print("(b) Theorem 3 read with the stated identity; N=2, edges 1->2 and 2->1, w12=w21=1, DST root N=2, child 1, n_l=1")
K1=[0,3]; K2=[0,Fr(3,2)]
D=sub(A,BK(K1)); print("  D = A - w12 B K1 =",[[str(x) for x in r] for r in D])
print("  row sums of D - lambda I: |lambda|+2 and 1+|lambda+3|; RHS of (22) = ||-w21 B K2||_inf =",inf_norm(BK(K2)))
print("  => region {min row sum <= 3/2} = closed disk |lambda+3| <= 1/2, contained in Re lambda <= -5/2")
# numerical sanity scan of the region on a grid in the closed right half plane
worst=min(min(abs(l)+2,1+abs(l+3)) for l in [complex(x/10,y/10) for x in range(0,301) for y in range(-300,301)])
print("  grid min over Re>=0 (|re|,|im|<=30) of min row sum =",round(worst,6),"> 3/2")
for name,sgn in (("protocol (4) sign, u_2 = K2 w21 (x1-x2)",-1),("sign printed in (20), u_2 = K2 w21 (x2-x1)",+1)):
    Mcl=add(D, scal(Fr(sgn),BK(K2)))
    cp=charpoly(Mcl)
    print("  closed loop",name,":",[[str(x) for x in r] for r in Mcl],"charpoly",[str(x) for x in cp],"det =",str(cp[-1]),
          "(det<0 => a real eigenvalue > 0); Hurwitz:",hurwitz(cp), "eig:",np.round(np.linalg.eigvals(np.array(Mcl,dtype=float)),6))
ev=(-3+17**0.5)/2
print("  true induced norm: A-BK1 has eigenvalue",ev,">0, so (||(D-lambda I)^-1||)^-1 = 0 <= RHS at lambda =",ev,"(condition (22) fails, as it should)")

print("(b2) same, N=3: DST edges (3,2),(2,1) (k1=2,k2=3), root 3 hears node 1 (w31=1), path (3,2),(2,1): n1=2, n2=1, l=2; all weights 1")
K1b=[1,0]; K2b=[0,Fr(3,2)]; K3b=[0,Fr(1,5)]
D1=sub(A,BK(K1b)); D2=sub(A,BK(K2b))
print("  node 1, condition (23): rows of D1-lambda I = |1+lambda|+1 and 2+|lambda| >= 2 on Re>=0 ; RHS ||B K2|| =",inf_norm(BK(K2b)))
print("  node 2, condition (22): rows of D2-lambda I = |lambda|+1/2 and 1+|lambda+3/2| >= 1/2 on Re>=0 ; RHS 2||B K3|| =",2*inf_norm(BK(K3b)))
print("  => with the stated identity both regions lie in Re lambda < 0 (node 1 region = disk |lambda+1| <= 1/2; node 2 region empty)")
for name,sgn in (("protocol (4) sign",-1),("sign printed in (20)",+1)):
    Z=[[Fr(0)]*2 for _ in range(2)]
    c3=scal(Fr(sgn),BK(K3b))
    rows=[[D1,BK(K2b)],[c3,add(D2,c3)]]
    Mx=[[rows[I][J][a][b] for J in range(2) for b in range(2)] for I in range(2) for a in range(2)]
    cp=charpoly(Mx)
    print("  closed loop",name,": charpoly",[str(x) for x in cp],"; Hurwitz (exact Routh):",hurwitz(cp),"; eig:",np.round(np.linalg.eigvals(np.array(Mx,dtype=float)),6))
print("(c) Example 2 with the printed gains")
K={1:[4,0],2:[Fr(21,8),Fr(3,8)],3:[Fr(5,2),Fr(1,2)],4:[Fr(5,2),Fr(1,2)],5:[Fr(3,2),Fr(1,2)],6:[1,0]}
blocks={1:(sub(A,BK(K[1])),inf_norm(BK(K[5])),"||BK5||"),2:(sub(A,BK(K[2])),inf_norm(BK(K[5])),"||BK5||"),
        3:(sub(A,BK(K[3])),inf_norm(BK(K[4])),"||BK4||"),4:(sub(A,BK(K[4])),2*inf_norm(BK(K[6])),"2||BK6||"),
        5:(sub(sub(A,BK(K[5])),BK(K[6])),inf_norm(BK(K[6])),"||BK6||")}
for i,(Dm,rhs,lab) in blocks.items():
    true=1/inf_norm(inv2(Dm)); print(f"  block {i}: at lambda=0 true (||D^-1||_inf)^-1 = {true} ; stated min-row-sum = {min_row(Dm)} ; RHS {lab} = {rhs} ;",
          "true-norm condition", "FAILS (0 in region)" if true<=rhs else "ok at 0", "; stated-identity value", ">" if min_row(Dm)>rhs else "<=", "RHS")
def big(K6):
    Z=[[Fr(0)]*2 for _ in range(2)]
    Bk=lambda k: BK(k); m=lambda X: X
    rows=[[sub(A,Bk(K[1])),Z,Z,Z,Bk(K[5])],
          [Z,sub(A,Bk(K[2])),Z,Z,Bk(K[5])],
          [Z,Z,sub(A,Bk(K[3])),Bk(K[4]),Z],
          [scal(-1,Bk(K6)),Z,Z,sub(A,Bk(K[4])),scal(-1,Bk(K6))],
          [scal(-1,Bk(K6)),Z,Z,Z,sub(sub(A,Bk(K[5])),Bk(K6))]]
    Mx=[[None]*10 for _ in range(10)]
    for I in range(5):
        for J in range(5):
            for a in range(2):
                for b in range(2): Mx[2*I+a][2*J+b]=rows[I][J][a][b]
    return Mx
for K6 in ([1,0],[0,0]):
    Mx=big(K6); cp=charpoly(Mx)
    print("  Example 2 closed loop (matrix as printed), K6 =",K6,": exact Routh-Hurwitz ->",hurwitz(cp),
          "; max Re eig (numpy) =",round(max(np.linalg.eigvals(np.array(Mx,dtype=float)).real),6))
print("ALL DONE")
