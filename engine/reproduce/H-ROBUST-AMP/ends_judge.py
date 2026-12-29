import json,sys
from collections import defaultdict,Counter
for part in ('1','2'):
    rows=[json.loads(l) for l in open('out/ENDS_part%s.jsonl'%part)]
    d=defaultdict(dict)
    for o in rows: d[(o['N'],o['edges'],o['r'])][o['lam']]=o['sign']
    c=Counter(); pat=Counter(); both=[]
    for (N,e,r),v in d.items():
        s0,s1=v['0'],v['1']
        pat[(N,r,s0,s1)]+=1
        if s0>0 and s1>0: both.append((N,e,r))
        c['yes' if (s0<=0 or s1<=0) else 'no']+=1
    print('part',part,dict(c),'both-amplify:',both[:5])
    for k in sorted(pat): print(k,pat[k])
