import sys, time; sys.path.insert(0, sys.argv[1]); import numpy as np, cont
t=time.time()
for g in ('p4','p6'):
    Gd=cont.group(g)
    med=dict(kind='R', op='TM', sig=0.0, ta=[(1,0,1.0)], tr=[(1,0,1.0)])
    k=np.array([1.0,0.4])
    pw=cont.PW(Gd,med,5); fd=cont.FD(Gd,med,24)
    print(g,'free |k|^2',k@k,'PW',pw.eig(k,2),'FD',fd.eig(k,2),'nw',pw.nw)
    M=Gd['V'][2]; print(' corner',M@M, pw.eig(M,2), fd.eig(M,2))
    # symmetry check on a random medium
    rng=np.random.default_rng(1)
    med=dict(kind='R', op='TM', sig=1.0, ta=[(1,0,rng.normal()),(1,1,rng.normal()),(2,1,rng.normal())], tr=[(1,0,rng.normal()),(2,0,rng.normal())])
    pw=cont.PW(Gd,med,6); fd=cont.FD(Gd,med,32)
    ks=[np.array([0.7,1.1])]+[gm@np.array([0.7,1.1]) for gm in Gd['PG'][1:4]]
    print(' sym PW',[round(float(pw.eig(q)[0]),9) for q in ks],' FD',[round(float(fd.eig(q)[0]),7) for q in ks])
    # periodicity in k: k + b1
    b1=Gd['Brec'][:,0]; print(' k+b1 PW',pw.eig(ks[0])[0],pw.eig(ks[0]+b1)[0],' FD',fd.eig(ks[0])[0],fd.eig(ks[0]+b1)[0])
    tt=time.time(); fd2=cont.FD(Gd,med,96 if g=='p4' else 72); a=fd2.eig(ks[0]); print(' FD hi build+1eig',round(time.time()-tt,2), a)
    tt=time.time(); pw2=cont.PW(Gd,med,12); a=pw2.eig(ks[0]); print(' PW hi nw',pw2.nw,'build+1eig',round(time.time()-tt,2),a)
    tt=time.time(); [pw2.eig(ks[0]) for _ in range(5)]; print(' PW hi per eig',(time.time()-tt)/5)
    tt=time.time(); [fd2.eig(ks[0]) for _ in range(5)]; print(' FD hi per eig',(time.time()-tt)/5)
print('t',time.time()-t)
