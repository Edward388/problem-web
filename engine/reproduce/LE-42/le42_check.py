# LE-42: exact counterexample to the ring-graph claim of Sec. 3.3, [Ring Graph] (ii), p. 191, of
# Y. Liu, C. Lageman, B. D. O. Anderson, G. Shi, Automatica 100 (2019) 187-193 (same text in arXiv:1701.03908v1, p. 11):
# "If N = 3l ... any alpha_k in S_L contains at most l zero entries", hence min |I_alpha| = 2N/3.
# Integer arithmetic only.
from math import gcd
ok=True
# 1. N = 12 (l = 4): alpha[v] = cos(pi v/2) = 1,0,-1,0,...; this is the cosine column of the paper's basis (18) with k = 3.
N=12
alpha=[[1,0,-1,0][v%4] for v in range(N)]
La=[2*alpha[v]-alpha[(v-1)%N]-alpha[(v+1)%N] for v in range(N)]
good=(La==[2*a for a in alpha])
print('N = 12: alpha =',alpha)
print('L alpha == 2 alpha:',good)
print('zero entries:',alpha.count(0),' claimed at most l =',N//3,'; |I_alpha| =',N-alpha.count(0),' claimed min =',2*N//3)
ok&=good and alpha.count(0)==6
# 2. Every N divisible by 12 up to 60: the same integer vector is an eigenvector (eigenvalue 2) with N/2 zeros > N/3.
for N in range(12,61,12):
    a=[[1,0,-1,0][v%4] for v in range(N)]
    La=[2*a[v]-a[(v-1)%N]-a[(v+1)%N] for v in range(N)]
    e=(La==[2*x for x in a]); z=a.count(0)
    print('N = %d: L alpha == 2 alpha: %s, zeros = %d, claimed at most l = %d' % (N,e,z,N//3))
    ok&=e and z==N//2 and z>N//3
# 3. Maximal number of zeros of a real Laplacian eigenvector of C_N for N divisible by 3, N <= 60:
#    A cos(2 pi k v/N - phi) can vanish on a full residue class, gcd(N,2k) points (k with 2k != 0 mod N).
bad=[]
for N in range(3,61,3):
    best=max([gcd(N,2*k) for k in range(1,N) if 2*k!=N]+[0])
    if best>N//3: bad.append((N,best,N//3))
print('N divisible by 3, N <= 60, where the maximal number of zeros exceeds l = N/3: (N, max zeros, l)')
print(bad)
ok&=(bad==[(12,6,4),(24,12,8),(36,18,12),(48,24,16),(60,30,20)])
print('ALL PASS' if ok else 'FAIL')
