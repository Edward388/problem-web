# Borot-Eynard, arXiv:1205.2261v2, Remark 6.4: are the curves 19A3, 11A3, 43A1 CM? (2026-12-21). Run: python3 be_cm_check.py (standard library only, a few seconds).

# r12: j-invariants and CM test of the Borot-Eynard elliptic curves (Cremona labels from arXiv 1205.2261 sec. 6.1.5). Own code.
from fractions import Fraction as Fr
curves={'14A4':[1,0,1,-1,0],'19A3':[0,1,1,1,0],'11A3':[0,-1,1,0,0],'43A1':[0,1,1,0,0],'32a1(ctrl CM)':[0,0,0,4,0],'27a1(ctrl CM)':[0,0,1,0,-7]}
def inv(a):
    a1,a2,a3,a4,a6=a
    b2=a1*a1+4*a2; b4=2*a4+a1*a3; b6=a3*a3+4*a6; b8=a1*a1*a6+4*a2*a6-a1*a3*a4+a2*a3*a3-a4*a4
    c4=b2*b2-24*b4; D=-b2*b2*b8-8*b4**3-27*b6*b6+9*b2*b4*b6
    return D, Fr(c4**3,D)
def ap(a,p):
    a1,a2,a3,a4,a6=a; N=1
    for x in range(p):
        for y in range(p):
            if (y*y+a1*x*y+a3*y-x**3-a2*x*x-a4*x-a6)%p==0: N+=1
    return p+1-N
CMD=[-3,-4,-7,-8,-11,-19,-43,-67,-163]  # fundamental discs of class number 1 (orders -12,-16,-27,-28 have same fields)
def kron(d,p):
    r=pow(d%p,(p-1)//2,p); return 0 if d%p==0 else (1 if r==1 else -1)
primes=[p for p in range(3,400) if all(p%q for q in range(2,int(p**.5)+1))]
for nm,a in curves.items():
    D,j=inv(a)
    line=f'{nm}: Delta={D} j={j} j integral={j.denominator==1}'
    aps={p:ap(a,p) for p in primes if D%p}
    for d in CMD:
        inert=[p for p in aps if kron(d,p)==-1]
        nz=sum(1 for p in inert if aps[p]!=0)
        line+=f' | D{d}: inert {len(inert)}, a_p!=0 at {nz}'
    print(line)
