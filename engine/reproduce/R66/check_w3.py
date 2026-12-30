#!/usr/bin/env python3
"""Independent check of W3 claims (A: tiling of Z^6 via Z_20; B: no lattice tiling). Exact integer arithmetic."""
import sys, itertools, time
E=[tuple(1 if j==i else 0 for j in range(6)) for i in range(6)]
def add(u,v): return tuple(a+b for a,b in zip(u,v))
Z=(0,)*6
W3=[Z,E[0],E[1],add(E[0],E[1]),E[2],E[3],add(E[2],E[3]),E[4],E[5],add(E[4],E[5])]
def downset():
    S=set(W3)
    for w in W3:
        for i in range(6):
            if w[i]>0:
                v=list(w); v[i]-=1
                if tuple(v) not in S: return False
    return len(S)==10
def claimA():
    phi=(1,11,2,8,4,14)
    img=[sum(c*p for c,p in zip(w,phi))%20 for w in W3]
    distinct=len(set(img))==10
    cnt=[0]*20
    for s in img:
        for t in (0,5): cnt[(s+t)%20]+=1
    return img, distinct, all(c==1 for c in cnt)
def claimB(a1):
    found=[]
    for a in itertools.product(range(10),repeat=5):
        x=(a1,)+a
        img={sum(c*p for c,p in zip(w,x))%10 for w in W3}
        if len(img)==10: found.append(x)
    return found
if __name__=='__main__':
    mode=sys.argv[1]; t=time.time()
    if mode=='A':
        print('downset',downset()); print('A',claimA())
    else:
        f=claimB(int(mode)); print('B a1=%s injective_count=%d'%(mode,len(f)), f[:3])
    print('time %.2fs'%(time.time()-t))
