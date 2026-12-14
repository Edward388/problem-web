from kl2 import *
import sys
def alt(x,y,k): return tuple(x if i%2==0 else y for i in range(k))
s,t,r=1,2,0
INF=10**9
for m in range(int(sys.argv[1]),int(sys.argv[2])+1):
    M=M3(INF,INF,m); found={}
    for a in range(1,m):
        b=m+4-a
        if b<1 or b>=m: continue
        for x0 in (s,):
            for y0 in (s,t):
                v=alt(x0,s+t-x0,a)+(r,)+alt(y0,s+t-y0,b)
                D=compute2(M,v); C=D['C']; vi=D['idx'][C.key(v)]
                for ui in range(len(D['E'])):
                    if ui in D['leq'][vi]:
                        z,rk=Zof(D,ui,vi)
                        if not lc(z): found.setdefault(tuple(z),[]).append((a,b,x0,y0,D['E'][ui],z==rk))
    print('m',m)
    for k,vv in sorted(found.items(),key=lambda kv:len(kv[0])): print('  ',k,len(vv),vv[:2])
