
from fractions import Fraction as F
from decimal import Decimal as Dm, getcontext
getcontext().prec=40
A=F(14,10000); B=F(35,100000); D=F(50); al=F(11,1000)
def dec(q): return Dm(q.numerator)/Dm(q.denominator)
print("Aalpha=",float(A*al)," 2Aalpha/3=",float(2*A*al/3), " alpha_max=",float(4*A**3*D/(243*B**2)))
for name,tp in [("A",F(84,10**7)),("B",F(12,10**6)),("C",F(14,10**6)),("D",F(18,10**6))]:
    # tau^-1 in 1/s (fractional S): value %/s / 100
    if tp>=A*al: print(name,"no equilibrium (tau^-1 >= A alpha)"); continue
    x0=B/(A-1/( (1/tp)*al))    # r0^2 = B/(A - (tau alpha)^-1), (tau alpha)^-1 = tp/al
    x0=B/(A-tp/al)
    r0=dec(x0).sqrt()
    S0=dec(tp)/(dec(al)*r0)
    # own Jacobian in (S, x=r^2)
    j11=-dec(al)*r0; j12=-dec(al)*S0/(2*r0)
    j21=2*dec(D);    j22=dec(D)*dec(A)/r0**3-3*dec(D)*dec(B)/r0**5
    # compare paper line1 entry (2,2) and line2
    p1=3*dec(D)*dec(B)/r0**5-dec(D)*dec(A)/r0**3
    p2=dec(D)/r0**3*(3*dec(tp)/dec(al)-2*dec(A))
    j12b=-dec(tp)/(2*dec(x0))
    tr=j11+j22; det=j11*j22-j12*j21
    disc=tr*tr-4*det
    if disc<0: im=(-disc).sqrt()/2; ev="%.6g +- %.6gi"%(tr/2,im)
    else: ev="%.6g, %.6g"%(tr/2+disc.sqrt()/2,tr/2-disc.sqrt()/2)
    print(name,"tau^-1[1/s]=",float(tp),"r0^2=",float(x0),"S0[%]=",float(S0*100))
    print("  J22 own=",float(j22)," paper line1=",float(p1)," paper line2=",float(p2)," J12 own=",float(j12)," paper(-tau^-1 r0^-2/2)=",float(j12b))
    print("  trace=",float(tr)," det=",float(det)," det formula 2D r0^-2(A al - tp)=",float(2*dec(D)/dec(x0)*(dec(A)*dec(al)-dec(tp))))
    print("  eigen:",ev)
# trace zeros by bisection on (2Aal/3, Aal)
def T(tp):
    x0=B/(A-tp/al); r0=dec(x0).sqrt()
    return -dec(al)*r0+dec(D)/r0**3*(3*dec(tp)/dec(al)-2*dec(A))
lo=2*A*al/3; hi=A*al
import itertools
N=4000
pts=[lo+(hi-lo)*F(k,N) for k in range(1,N)]
sg=[T(p)>0 for p in pts]
for k in range(len(pts)-1):
    if sg[k]!=sg[k+1]:
        a,b=pts[k],pts[k+1]
        for _ in range(60):
            m=(a+b)/2
            if (T(m)>0)==sg[k]: a=m
            else: b=m
        print("trace zero at tau^-1 = %.6g 1/s = %.6g %%/s"%(float(a),float(a)*100))
