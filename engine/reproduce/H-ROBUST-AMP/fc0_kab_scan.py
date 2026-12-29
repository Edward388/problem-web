import sys,os
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
from fc0_irreg import quantities
mx=-1;arg=None;n=0
for a in range(1,11):
    for b in range(a+1,21-a):
        q=quantities(a+b,[(i,a+j) for i in range(a) for j in range(b)]); s=q['T1']+q['T2']; n+=1
        Dp=-s/(2*(a+b)**2)
        if Dp>mx: mx,arg=Dp,(a,b)
print('K_{a,b}, a<b, a+b<=20:',n,'graphs; max Dprime',mx,'at',arg)
