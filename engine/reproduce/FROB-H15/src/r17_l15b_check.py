# r17_l15b_check.py - consistency check for L15b (known CM cases, predictions P-L15b-1/2). Run: python3 r17_l15b_check.py
import time
t0=time.time()
def primes(n):
    s=bytearray([1])*n; s[0]=s[1]=0
    for i in range(2,int(n**.5)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return [i for i in range(n) if s[i]]
def coeffs_pow(f,e,p):
    # f: dict exponent->coeff; returns dict of f^e mod p via repeated multiplication with dicts (sparse)
    r={0:1}; b=dict(f)
    while e:
        if e&1:
            n={}
            for i,a in r.items():
                for j,c in b.items():
                    n[i+j]=(n.get(i+j,0)+a*c)%p
            r={k:v for k,v in n.items() if v}
        e>>=1
        if e:
            n={}
            for i,a in b.items():
                for j,c in b.items():
                    n[i+j]=(n.get(i+j,0)+a*c)%p
            b={k:v for k,v in n.items() if v}
    return r
def binom_mod(n,k,p):
    from math import comb
    return comb(n,k)%p
def hasse_binomial(p, a_exp, const):
    # f = x^a_exp + const*x  (a_exp=3,const=-1) or x^3+1 handled separately: generic via binomial expansion of (x^d + c x^m)^e
    pass
viol={'E1':0,'E2':0,'J_tauc':0,'J_23':0,'J_1':0}; n={k:0 for k in viol}
for p in primes(3000):
    if p<7: continue
    e=(p-1)//2
    # E1: y^2 = x^3 - x = x(x^2-1); f^e = x^e (x^2-1)^e; coeff of x^(p-1): need x^(2j) with e+2j = p-1 -> 2j = e
    if e%2==0:
        j=e//2; h=binom_mod(e,j,p)*(-1)**(e-j)%p
    else: h=0
    inert = (p%4==3)
    n['E1']+=1
    if inert and h!=0: viol['E1']+=1
    if (not inert) and h==0: viol['E1']+=1
    # E2: y^2 = x^3+1; f^e = sum C(e,j) x^(3j); coeff x^(p-1): 3j = p-1
    h=binom_mod(e,(p-1)//3,p) if (p-1)%3==0 else 0
    inert=(p%3==2); n['E2']+=1
    if inert and h!=0: viol['E2']+=1
    if (not inert) and h==0: viol['E2']+=1
    # J: y^2 = x^5+1, genus 2. Cartier-Manin: M[i][j] = coeff of x^(p*i - j) in f^e, i,j in {1,2}
    def c(k):
        return binom_mod(e,k//5,p) if (k%5==0 and 0<=k//5<=e) else 0
    M=[[c(p*i-j) for j in (1,2)] for i in (1,2)]
    M2=[[sum(M[i][k]*M[k][j] for k in range(2))%p for j in range(2)] for i in range(2)]
    nil = all(x==0 for r in M2 for x in r)
    det=(M[0][0]*M[1][1]-M[0][1]*M[1][0])%p
    r5=p%5
    if r5==4:
        n['J_tauc']+=1; viol['J_tauc']+= (not nil)
    elif r5 in (2,3):
        n['J_23']+=1; viol['J_23']+= (not nil)
    elif r5==1:
        n['J_1']+=1; viol['J_1']+= (det==0)
for k in viol: print('PRED', k, 'primes =', n[k], 'violations =', viol[k])
print('elapsed %.2f s'%(time.time()-t0))
