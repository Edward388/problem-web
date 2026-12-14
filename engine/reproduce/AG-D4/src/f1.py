from kl2 import *
import sys,time
def alt(x,y,k): return tuple(x if i%2==0 else y for i in range(k))
s,t,r=1,2,0
fam=sys.argv[1]; m0,m1=int(sys.argv[2]),int(sys.argv[3])
for m in range(m0,m1+1):
    t0=time.time()
    if fam=='F1':  # m(r,s)=2, m(r,t)=inf
        M=M3(2,10**9,m); v=alt(s,t,5)+(r,)+alt(t,s,m-2); u=alt(s,t,m-3)
    D=compute2(M,v); C=D['C']; vi=D['idx'][C.key(v)]; ui=D['idx'][C.key(u)]
    z,rk=Zof(D,ui,vi)
    print(fam,m,'|[e,v]|',len(D['E']),'Z',z,'Z==rk',z==rk,'LC',lc(z),'P_e,v',D['P'][vi][0],'%.1fs'%(time.time()-t0),flush=True)
