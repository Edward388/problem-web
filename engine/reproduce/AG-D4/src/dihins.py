#!/usr/bin/env python3
"""Words for the targeted 'dihedral insertion' search (AG-D4). For a rank-3 Coxeter triangle with nodes 1,2,3 and a
chosen pair {s,t}, list words  [r] D1 r D2 ... r [Dk] with k = 1..KR occurrences of the third node r, each Dj a
nonempty alternating word in s,t (the end blocks may be empty), total length <= LMAX, dihedral blocks of length < m_st.
Usage: dihins.py s t r m LMAX KR   (prints one comma-separated 1-based word per line)."""
import sys
s,t,r,m,LMAX,KR=map(int,sys.argv[1:7])
if m==0: m=10**6
def alt(n):
    if n==0: return [[]]
    return [[(s if (i%2==0)==st else t) for i in range(n)] for st in (True,False)]
out=set()
def rec(prefix,k,left,first):
    # prefix ends with r (or is empty at start); add a block then maybe another r
    for n in range(0,min(left,m-1)+1):
        for b in alt(n):
            w=prefix+b
            if k>=1 and n>=0: out.add(tuple(w))
            if k<KR and left-n>=1 and (n>0 or first):
                rec(w+[r],k+1,left-n-1,False)
rec([],0,LMAX,True)
for w in sorted(out,key=lambda x:(len(x),x)):
    if w.count(r)>=1: print(','.join(map(str,w)))
