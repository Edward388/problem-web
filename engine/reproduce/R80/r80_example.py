"""R80 reproduce script: an explicit exact non-kite quadrilateral attracted to the square by the ear-incenter map.

Builds a strictly convex cyclic quadrilateral P with rational coordinates whose side and diagonal lengths are rational,
applies the ear-incenter map I in exact rational arithmetic (fractions.Fraction, integer square roots only), and checks:
P is strictly convex, P is not symmetric about either diagonal (not a kite), and I(P) is exactly a square.
Standard library only; runs in well under a second:  python3 -I r80_example.py
"""
from fractions import Fraction as F
from math import isqrt
def rsqrt(x):
    n,d=x.numerator,x.denominator; a,b=isqrt(n),isqrt(d)
    if a*a!=n or b*b!=d: raise ValueError('not a rational square')
    return F(a,b)
def cm(a,b): return (a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0])
def unit(t): return ((1-t*t)/(1+t*t), 2*t/(1+t*t))   # e^{i b}, tan(b/2)=t
def unit_tan(T):  # e^{i b} from tan b = T, 0<b<pi/2
    c=1/rsqrt(1+T*T); return (c, T*c)
b1=unit(F(5,24)); b2=unit(F(2,9)); b3=unit_tan(F(897,2296))
s=[(F(1),F(0))]
for b in (b1,b2,b3): s.append(cm(s[-1],b))
V=[]
for x in s:
    y=cm(x,x); V.append(cm(y,y))
def d2(p,q): return (p[0]-q[0])**2+(p[1]-q[1])**2
def L(p,q): return rsqrt(d2(p,q))
def I(V):
    n=len(V); W=[]
    for i in range(n):
        P,Q,R=V[i-1],V[i],V[(i+1)%n]
        a,b,c=L(Q,R),L(P,R),L(P,Q)
        W.append(((a*P[0]+b*Q[0]+c*R[0])/(a+b+c),(a*P[1]+b*Q[1]+c*R[1])/(a+b+c)))
    return W
def cross(o,a,b): return (a[0]-o[0])*(b[1]-o[1])-(a[1]-o[1])*(b[0]-o[0])
def strictly_convex(V):
    c=[cross(V[i],V[(i+1)%4],V[(i+2)%4]) for i in range(4)]
    return all(x>0 for x in c) or all(x<0 for x in c)
def is_square(W):
    e=[(W[(i+1)%4][0]-W[i][0],W[(i+1)%4][1]-W[i][1]) for i in range(4)]
    # each edge is the previous one turned by +90 deg (or all by -90 deg)
    rp=all(e[(i+1)%4]==(-e[i][1],e[i][0]) for i in range(4)); rm=all(e[(i+1)%4]==(e[i][1],-e[i][0]) for i in range(4))
    return (rp or rm) and e[0]!=(0,0)
def kite_about(V,i):  # symmetric about diagonal v_i v_{i+2}: |v_i v_{i+1}|=|v_i v_{i-1}| and |v_{i+2}v_{i+1}|=|v_{i+2}v_{i-1}|
    return d2(V[i],V[(i+1)%4])==d2(V[i],V[i-1]) and d2(V[(i+2)%4],V[(i+1)%4])==d2(V[(i+2)%4],V[i-1])
print('P vertices (exact):'); [print('  v%d ='%(i+1),p[0],',',p[1]) for i,p in enumerate(V)]
print('all on unit circle:',all(p[0]**2+p[1]**2==1 for p in V))
print('strictly convex:',strictly_convex(V))
print('kite about v1v3:',kite_about(V,0),' kite about v2v4:',kite_about(V,1))
print('squared side lengths:',[d2(V[i],V[(i+1)%4]) for i in range(4)])
W=I(V)
print('I(P) vertices (exact):'); [print('  w%d ='%(i+1),p[0],',',p[1]) for i,p in enumerate(W)]
print('I(P) is a square:',is_square(W))
print('Every later iterate is a square as well (I commutes with similarities and with cyclic relabelling, so the image of a square is a square).')

# ---- numerical sanity checks (floating point, not part of the exact certificate) ----
import math
def Ifl(V):
    n=len(V); W=[]
    for i in range(n):
        P,Q,R=V[i-1],V[i],V[(i+1)%n]
        a=math.dist(Q,R); b=math.dist(P,R); c=math.dist(P,Q)
        W.append(((a*P[0]+b*Q[0]+c*R[0])/(a+b+c),(a*P[1]+b*Q[1]+c*R[1])/(a+b+c)))
    return W
def G(a,c): return (1+math.cos(a)+(math.cos(c)-math.cos(a))/math.sin(a+c))/(1+math.sin(a))
worst=0.0; worst_conv=0.0
N=40
for i in range(1,N):
    for j in range(1,N):
        a=i*math.pi/(2*N); c=j*math.pi/(2*N)
        V=[(-1/math.tan(a),0.0),(0.0,1.0),(1/math.tan(c),0.0),(0.0,-1.0)]
        W=Ifl(V); t=W[1][1]
        worst=max(worst,abs((W[1][0]-W[0][0])/t-G(a,c)),abs((W[2][0]-W[1][0])/t-G(c,a)))
        x,y=a,c
        for k in range(200): x,y=math.atan(1/G(x,y)),math.atan(1/G(y,x))
        worst_conv=max(worst_conv,abs(x-math.pi/4),abs(y-math.pi/4))
print('kite half-angle formula cot a\' = G(a,c) vs direct map, 39 x 39 grid: max error %.1e'%worst)
print('kite half-angles after 200 steps, same grid: max |angle - pi/4| = %.1e'%worst_conv)
