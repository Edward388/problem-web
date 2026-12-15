import sys, itertools
import os; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'NR-W1'))
from whitney import whitney
# Larson family with small rank: all k, m, sorted class vectors with rank r = sum(a)-m in 5..12; record best R at index 3
best={}
for k in range(2,14):
    for m in range(1,k):
        def gen(k, smax, lo=1):
            if k==0: yield (); return
            for x in range(lo, smax+1):
                for rest in gen(k-1, smax, x): yield (x,)+rest
        for a in gen(k, 13):
            r=sum(a)-m
            if r<5 or r>12: continue
            W,_=whitney(a,m)
            if len(W)<6: continue
            R=W[2]*W[4]/W[3]**2
            f=[i for i in range(1,len(W)-1) if W[i]**2<W[i-1]*W[i+1]]
            if f: print("FAIL",k,m,a,f)
            if R>best.get(r,(0,))[0]: best[r]=(R,k,m,a,W[:6])
for r in sorted(best): print(r, best[r])
