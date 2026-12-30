import sys,time,json; sys.path.insert(0,sys.argv[1]); import numpy as np, cont
rec=json.loads(open(sys.argv[2]).read().splitlines()[int(sys.argv[3])]); Gd=cont.group(rec['grp']); m=rec['med']
code=sys.argv[4]; res=int(sys.argv[5]); S=cont.PW(Gd,m,res,256) if code=='A' else cont.FD(Gd,m,res)
Mk=np.array([np.pi,np.pi]); ks=[Mk, np.array([3.076,2.961]), np.array([3.10,3.0]), np.array([3.05,2.90]), np.array([3.0,2.8]), np.array([np.pi,3.0]), np.array([3.06,3.06])]
for k in ks: e=S.eig(k,2); print(code,res,np.round(k,3),'%.6f %.6f'%(e[0],e[1]),flush=True)
