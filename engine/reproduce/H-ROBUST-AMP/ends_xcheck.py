import json,sys,os
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import graph_full as B, dbta_weakpair as C
from lumped_kab import rho_kn, Dual
ok=bad=0
for l in open('out/ENDS_part1.jsonl'):
    o=json.loads(l)
    if o['r']!='w': continue
    N=o['N']; e=eval(o['edges']); lam=Fr(o['lam'])
    D=C.rho_prime(B.simple_graph(N,e),lam)-rho_kn(N,Dual(1,1),lam).d
    if D==Fr(o['D']): ok+=1
    else: bad+=1
print('Code C vs Code B weak, N<=6, lam in {0,1}: equal',ok,'differ',bad)
