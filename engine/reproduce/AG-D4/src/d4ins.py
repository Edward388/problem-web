#!/usr/bin/env python3
"""AG-D4 targeted search: for each rank-3 triangle (a,b,c) given on the command line as a_b_c (inf allowed), and for
each pair of nodes with finite label m >= 5, run klzg in lower-ideal mode (env IDEAL) on every 'dihedral insertion'
word from dihins.py: up to 2 insertions of the third node with total length <= min(20, m+8), and, for m <= 7, up to 3
insertions with total length <= 16. All intervals [u,v'] inside each ideal [e,v] are tested. Words are run shortest first; the
search for a triangle stops at its first Z failure. Output: one line per triangle.
Usage: d4ins.py NPROC KLZG tri1 tri2 ..."""
import sys, os, subprocess, multiprocessing as mp
HERE=os.path.dirname(os.path.abspath(__file__))
KLZG=os.environ.get("KLZG","")
def lab(x): return 0 if x=='inf' else int(x)
def words(s,t,r,m,L,K):
    out=subprocess.run([sys.executable,os.path.join(HERE,'dihins.py'),str(s),str(t),str(r),str(m),str(L),str(K)],capture_output=True,text=True).stdout.split()
    return out
def run(tri):
    a,b,c=map(lab,tri.split('_'))
    # nodes 1,2,3: m12=a, m13=b, m23=c
    M=f"1,{a},{b}/{a},1,{c}/{b},{c},1"
    pairs=[(1,2,3,a),(1,3,2,b),(2,3,1,c)]
    ws=[]
    for s,t,r,m in pairs:
        if m==0 or m<5: continue
        ws+=words(s,t,r,m,min(20,m+8),2)+(words(s,t,r,m,16,3) if m<=7 else [])
    ws=sorted(set(ws),key=lambda w:(w.count(',')),)
    n=0; maxl=0
    for w in ws:
        n+=1; maxl=max(maxl,w.count(',')+1)
        o=subprocess.run([KLZG,tri,M,'60','1','2000000'],env=dict(os.environ,IDEAL=w,OMP_NUM_THREADS='1'),capture_output=True,text=True).stdout
        if 'ABORT' in o or 'identity check' not in o: return f"{tri} | ERROR on word {w}"
        bad=[l for l in o.splitlines() if 'identity check' in l and not ' 0 bad' in l]
        if bad: return f"{tri} | IDENTITY-BAD {w} {bad[0]}"
        mf=[l for l in o.splitlines() if 'MINFAIL' in l]
        if mf and 'none' not in mf[0]:
            return f"{tri} | FAIL after {n} words | {mf[0].strip()}"
    return f"{tri} | pass | {n} words, max length {maxl}"
if __name__=='__main__':
    NP=int(sys.argv[1]); tris=sys.argv[3:]
    with mp.Pool(NP) as p:
        for line in p.imap_unordered(run,tris): print(line,flush=True)
