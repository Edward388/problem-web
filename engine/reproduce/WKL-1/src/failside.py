# failure side of the Schubert boundary: v = D_7 r D_{m-2} (no label 2) and v = D_a r D_b with a 2, exact, m <= MMAX
import sys,time
from zideal import build,tri,lc
def D(k,s): t=5-s; return [s if i%2==0 else t for i in range(k)]
t0=time.time(); bad=[]
for m in range(9,int(sys.argv[1])+1):
  for (a,b) in [(3,3),(4,7),(5,5)]:
    w=D(7,2)+[1]+D(m-2,3); I=build(tri(a,b,m),w)
    f,z=I.zf(I.e); ok=(I.L[I.top]==len(w)) and not lc(z) and z[4:7]==[16,21,28]
    if not ok: bad.append((m,a,b,z))
print('no-2 family m=9..%s: exceptions'%sys.argv[1],bad,round(time.time()-t0,1))
