from kl2 import *
import itertools
def alt(x,y,k): return tuple(x if i%2==0 else y for i in range(k))
s,t,r=1,2,0; INF=10**9
vals=[3,4,5,6,7,INF]
res={}
for b,c in itertools.combinations_with_replacement(vals,2):
    M=M3(b,c,7); got=None
    for x0 in (s,t):
        for y0 in (s,t):
            v=(r,)+alt(x0,s+t-x0,6)+(r,)+alt(y0,s+t-y0,6)+(r,)
            C=Cox(M); k=C.key(v)
            if k is None or len(k)!=15: continue
            D=compute2(M,v); vi=D['idx'][k]
            for ui in D['leq'][vi]:
                if D['L'][ui]!=7: continue
                z,rk=Zof(D,ui,vi)
                if not lc(z): got=(x0,y0,D['E'][ui],z); break
            if got: break
        if got: break
    print((b if b<INF else 'inf', c if c<INF else 'inf'), got, flush=True)
