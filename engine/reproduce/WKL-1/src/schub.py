"""schub.py (WELL_KL, round 3; v2 2026-12-14: every block may start with either letter -- v1 used one start letter for all blocks and missed e.g. D_7(2) r D_7(3)): search Schubert (u = e) failures of log-concavity of Z_{e,v} = IH Poincare polynomial
(= graded rank of the Soergel module) in a rank-3 group W(a,b,c), over insertion words D_0 r D_1 r ... r D_k on the
edge {2,3} (label c) with third node r = 1, k <= K insertions, total length <= LMAX.  Checkpoint: one line per length.
usage: python3 schub.py a b c K LMAX TLIMIT_s [out]"""
import sys,time,itertools
sys.path.insert(0,(__file__.rsplit('/',1)[0] if '/' in __file__ else '.')+'/../../../r2/code/T_AGD4')
from zideal import build,tri,lc
def D(k,first): s,t=(2,3) if first==2 else (3,2); return [s if i%2==0 else t for i in range(k)]
def words(n,K,c):
    cmax=c-1 if c else n
    for k in range(1,K+1):
        tot=n-k
        if tot<0: continue
        for parts in itertools.product(range(0,min(tot,cmax)+1),repeat=k+1):
            if sum(parts)!=tot: continue
            if any(p==0 for p in parts[1:-1]): continue
            for fs in itertools.product((2,3),repeat=k+1):
                if any(p==0 and f==3 for p,f in zip(parts,fs)): continue
                w=[]
                for i,(p,f) in enumerate(zip(parts,fs)):
                    if i: w.append(1)
                    w+=D(p,f)
                yield w
def main():
    # optional (2026-12-15): LMIN SHARD NSH -- only lengths LMIN..LMAX, only words with index % NSH == SHARD (lengths run in parallel)
    a,b,c,K,LMAX,TL=map(int,sys.argv[1:7]); M=tri(a,b,c); out=open(sys.argv[7],'a') if len(sys.argv)>7 else sys.stdout
    LMIN,SH,NSH=(map(int,sys.argv[8:11]) if len(sys.argv)>10 else (4,0,1))
    t0=time.time(); seen=set()
    for n in range(LMIN,LMAX+1):
        cnt=0; fails=[]; part=False
        for i,w in enumerate(words(n,K,c)):
            if i%NSH!=SH: continue
            I=build(M,w)
            if I.L[I.top]!=n: continue
            key=tuple(w)
            if key in seen: continue
            seen.add(key); cnt+=1
            f,z=I.zf(I.e)
            if not lc(z): fails.append((w,z))
            if time.time()-t0>TL: part=True; break
        print('LEN',n,'words',cnt,'fails',len(fails),('FIRST %s %s'%fails[0] if fails else ''),round(time.time()-t0),
              ('shard %d/%d'%(SH,NSH) if NSH>1 else ''),('PARTIAL' if part else ''),file=out,flush=True)
        if fails or part: break
main()
