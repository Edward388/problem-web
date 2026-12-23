# Direct Lie-transform computation of the order-6 normal-form coefficient of
# u_a u_b u_c conj(u_-a) conj(u_-b) conj(u_-c), c = -(a+b), for i u_t = |D|^alpha u + |u|^2 u on T.
# Conventions: {u_k, conj u_l} = -i delta_kl, H = sum w_k |u_k|^2 + (1/2) sum_{k1+k2=k3+k4} u u conj(u) conj(u),
# {H2, chi4} + P4 = Z4, Z6 = resonant part of (1/2){P4 + Z4, chi4}. Also prints the closed form (adviser) and the ratio.
# Run: python3 nf6_bracket.py

import itertools, sys, math
from fractions import Fraction
def run(alpha, a, b, exact=False):
    c=-(a+b)
    w=lambda k: abs(k)**alpha
    # monomial: (tuple sorted u, tuple sorted ubar)
    def mono(us,vs): return (tuple(sorted(us)),tuple(sorted(vs)))
    def P4(m):
        us,vs=m
        if len(us)!=2 or len(vs)!=2 or sum(us)!=sum(vs): return 0.0
        return 0.5*(2 if us[0]!=us[1] else 1)*(2 if vs[0]!=vs[1] else 1)
    def Delta(m): return sum(w(k) for k in m[0])-sum(w(k) for k in m[1])
    def isres(m): return abs(Delta(m))<1e-12
    def A(m): return 2*P4(m) if isres(m) else P4(m)       # P4 + Z4
    def X(m):                                            # chi4 = i P4/Delta on nonresonant
        return 0 if isres(m) else 1j*P4(m)/Delta(m)
    def d(m,kind,k):  # derivative: returns (coef, monomial) or None
        us,vs=list(m[0]),list(m[1])
        L=us if kind=='u' else vs
        n=L.count(k)
        if n==0: return None
        L.remove(k); return n,(us,vs)
    def bracket_target(m1,m2,T):
        tot=0
        modes=set(m1[0]+m1[1]+m2[0]+m2[1])
        for k in modes:
            for s,(k1,k2) in ((1,('u','v')),(-1,('v','u'))):
                d1=d(m1,k1,k); d2=d(m2,k2,k)
                if d1 and d2:
                    mm=mono(d1[1][0]+d2[1][0], d1[1][1]+d2[1][1])
                    if mm==T: tot+= -1j*s*d1[0]*d2[0]
        return tot
    F=[('u',a),('u',b),('u',c),('v',-a),('v',-b),('v',-c)]
    T=mono([a,b,c],[-a,-b,-c])
    pairs=set()
    for S in itertools.combinations(range(6),3):
        Sp=[i for i in range(6) if i not in S]
        Su=[F[i][1] for i in S if F[i][0]=='u']; Sv=[F[i][1] for i in S if F[i][0]=='v']
        Ru=[F[i][1] for i in Sp if F[i][0]=='u']; Rv=[F[i][1] for i in Sp if F[i][0]=='v']
        if len(Su)==1:   # m1 gets u_k
            k=sum(Sv)-sum(Su); m1=mono(Su+[k],Sv); m2=mono(Ru,Rv+[k])
        elif len(Su)==2:
            k=sum(Su)-sum(Sv); m1=mono(Su,Sv+[k]); m2=mono(Ru+[k],Rv)
        else: continue
        pairs.add((m1,m2))
    coef=0
    for m1,m2 in pairs:
        aa=A(m1); xx=X(m2)
        if aa and xx: coef+=0.5*aa*xx*bracket_target(m1,m2,T)
    return coef
def adviser(alpha,a,b):
    c=-(a+b); w=lambda k: abs(k)**alpha
    xs=[a,b,c]; E=sum(w(x) for x in xs)
    s=sum(1/(E-2*w(x)) for x in xs)
    for i,j in itertools.combinations(range(3),2):
        z=[t for t in range(3) if t not in (i,j)][0]
        s+=2/(w(xs[z])-w(xs[i]-xs[j]))
    return s
for (a,b) in [(1,2),(1,3),(2,3),(1,4),(2,5)]:
    for al in [0.5,1.5,2,2.5,3,4,5,0.7]:
        try:
            C=run(al,a,b); D=adviser(al,a,b)
        except ZeroDivisionError: C=D=float('nan')
        print(a,b,-(a+b),al, C, D, (C/D if abs(D)>1e-14 else None))
