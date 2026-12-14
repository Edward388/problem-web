import numpy as np
exec(open('k1b.py').read().split('print(k1(1.0)')[0])
bs=np.concatenate([0.5+np.logspace(-5,-1,60),np.linspace(0.61,2.5,80)])
K1=np.array([k1(b,n=400001) for b in bs])
np.save('k1tab.npy',np.vstack([bs,K1]))
for e in [1e-5,1e-4,1e-3,1e-2]:
    i=np.argmin(abs(bs-0.5-e)); print('eps',bs[i]-0.5,'k1',K1[i])
for a in [-0.001,-0.01,-0.02,-0.05,-0.1,-0.25,-0.5,-1.0]:
    k=1/bs+a*K1; i=np.argmax(k); print(a,'kmax1',k[i],'at beta',bs[i])
