# Analysis of job 32163654 (logs copied to wells/FROB/m1out/): A vs B agreement, isogeny-class dedupe, Poisson MLE of the exponent beta in rate c p^-beta per class.
# Usage: m1_analyse.py LOGDIR [CURVES.json [B_FIRST B_LAST]]   (B range default 0 60, as in r6/code/m1.sbatch; CURVES.json default m1_curves.json next to this file)
# B23 three-way counting, holds side (2026-12-23): a curve of the planned B range with no complete A or B result (CURVE line with the planned pmax and its
# CHECKED line) is UNDECIDED, never counted as agreeing; a curve without a complete A result is UNDECIDED for the rate fit (its class is left out of the fit
# and counted). Before this fix the agreement count looped over B only, so a missing A or B result was silently "no mismatch".
import glob,collections,math,sys,os,json
d=sys.argv[1] if len(sys.argv)>1 else 'm1out'
cj=sys.argv[2] if len(sys.argv)>2 else os.path.join(os.path.dirname(os.path.abspath(__file__)),'m1_curves.json')
blo,bhi=(int(sys.argv[3]),int(sys.argv[4])) if len(sys.argv)>4 else (0,60)
PMAX={'A':20000,'B':1500}
A={};B={};last={}
for f in glob.glob(d+'/*.out'):
    cur=None
    for line in open(f):
        w=line.split()
        if w[:1]==['CURVE']:
            cur=(w[1],w[2],int(w[3]),list(map(int,w[5:])))
            if int(w[4])!=len(cur[3]): cur=None          # malformed line: not used (undecided)
        elif w[:1]==['CHECKED'] and cur and cur[0]==w[1]:
            if cur[2]==PMAX.get(cur[1]): (A if cur[1]=='A' else B)[cur[0]]=cur[3]
            cur=None
if os.path.exists(cj):
    labels=[c['label'] for c in json.load(open(cj))['data']]
else:
    print('WARNING: no curves file %s: curves with no output at all cannot be counted as undecided'%cj)
    labels=sorted(set(A)|set(B))
planB=labels[blo:bhi] if os.path.exists(cj) else sorted(B)
agree=differ=0; und=[]
for l in planB:
    if l not in A or l not in B: und.append(l); continue
    if set(p for p in A[l] if p<=1500)==set(B[l]): agree+=1
    else: differ+=1
print("A",len(A),"B",len(B),"planned curves",len(labels),"planned B",len(planB))
print("A/B p<=1500: agree %d, differ %d, undecided %d (no complete A or B result) %s"%(agree,differ,len(und),und))
print("A/B verdict:", "differ" if differ else ("agree on all planned B curves" if not und else "NOT JUDGED for %d curves (agree on the other %d)"%(len(und),agree)))
print("UNDECIDED AB_agreement = %d"%len(und))
cls=collections.defaultdict(set); cls_und=set()
for l in labels:
    c=l.rsplit('.',2)[0]
    if l in A: cls[c].update(A[l])
    else: cls_und.add(c)
for c in cls_und: cls.pop(c,None)
N=len(cls); pr=[p for p in range(3,20001) if all(p%q for q in range(2,int(p**.5)+1))]
bins=[(30,100),(100,1000),(1000,20000)]
obs=[sum(1 for h in cls.values() for p in h if lo<p<=hi) for lo,hi in bins]
S=lambda b,lo,hi: sum(p**-b for p in pr if lo<p<=hi)
res=[]
for k in range(80,260):
    b=k/100; s=[S(b,lo,hi) for lo,hi in bins]; c=sum(obs)/(N*sum(s)) if N and sum(obs) else 0
    if c>0: res.append((sum(o*math.log(N*c*x)-N*c*x for o,x in zip(obs,s)),b))
if res:
    m=max(res); ci=[b for l,b in res if l>m[0]-1.92]
    print("classes",N,"obs",obs,"MLE beta",m[1],"95% range",ci[0],ci[-1],"(classes left out, a curve without a complete A result:",len(cls_und),")")
else: print("classes",N,"obs",obs,"MLE beta undecided (no hits or no complete class)")
print("UNDECIDED rate_fit_classes = %d"%len(cls_und))
