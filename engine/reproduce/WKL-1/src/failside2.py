# with-2 family: first Schubert failure among single-insertion words D_a r D_b, m = 6..MMAX, for (2,3,m) and (2,5,m)
import sys,time
from zideal import build,tri,lc
def D(k,s): t=5-s; return [s if i%2==0 else t for i in range(k)]
t0=time.time()
for b0 in (3,5):
  res=[]
  for m in range(6,int(sys.argv[1])+1):
    best=None
    for n in range(6,m+6):
      for a1 in range(1,min(n,m)):
        for s2 in (2,3):
          if n-1-a1>=m or n-1-a1<1: continue
          w=D(a1,2)+[1]+D(n-1-a1,s2); I=build(tri(2,b0,m),w)
          if I.L[I.top]!=len(w): continue
          f,z=I.zf(I.e)
          if not lc(z): best=(len(w),z[:8]); break
        if best: break
      if best: break
    res.append((m,best[0]-m if best else None))
  print('(2,%d,m): (m, first failing length - m):'%b0,res,round(time.time()-t0,1))
