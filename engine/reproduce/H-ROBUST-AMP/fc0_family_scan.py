import sys,os
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
from fc0_irreg import quantities
def clique(off,k): return [(off+i,off+j) for i in range(k) for j in range(i+1,k)]
def S(N,e):
    q=quantities(N,e); return q['T1']+q['T2'], -(q['T1']+q['T2'])/(2*N*N)
print('K_a -bridge- K_b (bridge between vertex 0 of each):  Dprime sign')
for a in range(2,10):
    row=[]
    for b in range(a,13):
        e=clique(0,a)+clique(a,b)+[(0,a)]; s,Dp=S(a+b,e); row.append(f"{b}:{Dp:+.2e}")
    print('a=',a,' '.join(row))
print('K_b with pendant path/tree variants')
for b in range(3,12):
    # K_b plus a triangle sharing ... triangle attached by a bridge = a=3 above; K_b with one pendant vertex
    e=clique(0,b)+[(0,b)]; s,Dp=S(b+1,e)
    e2=clique(0,b)+[(0,b),(b,b+1)]; s2,Dp2=S(b+2,e2)
    print(b,'pendant',f"{Dp:+.2e}",'pendant path2',f"{Dp2:+.2e}")
