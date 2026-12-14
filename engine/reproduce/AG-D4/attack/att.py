#!/usr/bin/env python3
"""Run klzga (long-double klzg copy) in lower-ideal mode on each word of a word file. One summary line per job;
prints every Z failure at once.  Usage: att.py TAG MATRIX WORDFILE NPROC"""
import sys, os, subprocess, multiprocessing as mp, re
KL=os.path.join(os.path.dirname(os.path.abspath(__file__)),'klzga')
TAG,M,WF,NP=sys.argv[1],sys.argv[2],sys.argv[3],int(sys.argv[4])
def run(w):
    o=subprocess.run([KL,TAG,M,'60','1','4000000'],env=dict(os.environ,IDEAL=w,OMP_NUM_THREADS='1'),capture_output=True,text=True).stdout
    L=w.count(',')+1
    if 'ABORT' in o or 'identity check' not in o: return (w,L,'ERROR',o[-300:])
    ide=re.search(r'identity check: (\d+) bad',o).group(1)
    n=int(re.search(r'elements (\d+)',o).group(1)); t=int(re.search(r'intervals tested (\d+)',o).group(1))
    mf=[l.strip() for l in o.splitlines() if 'MINFAIL' in l][0]
    return (w,L,'OK',(int(ide),n,t,mf))
ws=[l.strip() for l in open(WF) if l.strip()]
nw=0; tot=0; maxn=0; maxl=0; bad=0; err=0; fails=0
with mp.Pool(NP) as p:
    for w,L,st,r in p.imap_unordered(run,ws):
        nw+=1
        if st=='ERROR': err+=1; print(f"ERROR {TAG} {w} {r!r}",flush=True); continue
        ide,n,t,mf=r
        if ide: bad+=1; print(f"IDBAD {TAG} {w} bad={ide}",flush=True); continue
        tot+=t; maxn=max(maxn,n); maxl=max(maxl,L)
        print(f"OK {L} {n} {t} {'FAILZ' if 'none' not in mf else '-'}",flush=True)
        if 'none' not in mf: fails+=1; print(f"FAIL {TAG} v={w} ideal={n} {mf}",flush=True)
print(f"SUMMARY {TAG} {M} {os.path.basename(WF)} words={nw} maxlen={maxl} maxideal={maxn} intervals={tot} idbad={bad} errors={err} Zfail={fails}",flush=True)
