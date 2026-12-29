import sys,os,pickle
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
import numpy as np
from fc0_irreg import quantities
gs=pickle.load(open(os.path.join(HERE,'out','fc0_graphs7.pkl'),'rb'))
rows=[]
for N,e in gs:
    q=quantities(N,e); d=q['d']; A=q['A']; pit=q['pit']
    if np.ptp(d)==0: 
        rows.append((N,e,q['T1'],q['T2'],None)); continue
    db=d.mean(); E=[(u,v) for u,v in e]
    meas=dict(
      vard=((d-db)**2).sum(),
      edinv=sum((1/d[u]-1/d[v])**2 for u,v in E),
      alb=sum(abs(d[u]-d[v]) for u,v in E),
      cs=max(np.linalg.eigvalsh(A))-db,
      hdeg=((d-db)**2/d).sum(),
      pit2=((pit-1)**2).sum(),
      edsq=sum((d[u]-d[v])**2 for u,v in E),
      edinvw=sum((1/d[u]-1/d[v])**2*d[u]*d[v] for u,v in E),
    )
    rows.append((N,e,q['T1'],q['T2'],meas))
pickle.dump(rows,open(os.path.join(HERE,'out','fc0_rows7.pkl'),'wb'))
nr=[r for r in rows if r[4]]
print('regular',len(rows)-len(nr),'max|T1|,|T2| on regular',max(abs(r[2])+abs(r[3]) for r in rows if not r[4]))
S=np.array([r[2]+r[3] for r in nr]); T1=np.array([r[2] for r in nr]); T2=np.array([r[3] for r in nr])
print('nonregular',len(nr),'min S',S.min(),'min T1',T1.min(),'max T2',T2.max())
ratio=-T2/T1; k=ratio.argmax(); print('max -T2/T1',ratio.max(),nr[k][0],nr[k][1])
for N in range(3,8):
    m=[i for i,r in enumerate(nr) if r[0]==N]; print(N,'max -T2/T1',ratio[m].max())
for key in nr[0][4]:
    I=np.array([r[4][key] for r in nr])
    print(f"{key:8s} min S/I {np.min(S/I):.4g}  min T1/I {np.min(T1/I):.4g}  max -T2/I {np.max(-T2/I):.4g}")
