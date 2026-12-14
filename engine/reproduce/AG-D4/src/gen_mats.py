"""gen_mats.py (window 6, AG/rep agent, 2026-12-13): Coxeter matrices for the D2 test and the reverse test.
Prints lines "NAME MATRIX" (MATRIX: rows '/', entries ',', 0 = infinity) for set D2, R3 (rank-3 parabolics) or REV.
Usage: python3 gen_mats.py D2|R3|REV"""
import sys, random, itertools
INF=0
def empty(n): return [[1 if i==j else 2 for j in range(n)] for i in range(n)]
def edge(M,a,b,m): M[a][b]=M[b][a]=m
def path(labels):
    M=empty(len(labels)+1)
    for i,m in enumerate(labels): edge(M,i,i+1,m)
    return M
def cycle(labels):
    n=len(labels); M=empty(n)
    for i,m in enumerate(labels): edge(M,i,(i+1)%n,m)
    return M
def complete(n,m=3):
    M=empty(n)
    for a,b in itertools.combinations(range(n),2): edge(M,a,b,m)
    return M
def fmt(M): return '/'.join(','.join(str(x) for x in r) for r in M)
def A(n): return path([3]*(n-1))
def B(n): return path([3]*(n-2)+[4])
def D(n):
    M=path([3]*(n-2)); M=[r+[2] for r in M]+[[2]*(n-1)+[1]]; edge(M,n-3,n-1,3); return M
def E(n):
    M=empty(n); edge(M,0,2,3); edge(M,1,3,3)
    for k in range(2,n-1): edge(M,k,k+1,3)
    return M
def Bt(n):   # affine B_n, rank n+1: fork 0,1 -> 2, path to n, last edge 4
    M=empty(n+1); edge(M,0,2,3); edge(M,1,2,3)
    for k in range(2,n-1): edge(M,k,k+1,3)
    edge(M,n-1,n,4); return M
def Ct(n): return path([4]+[3]*(n-2)+[4])
def Dt(n):   # affine D_n, rank n+1
    M=empty(n+1); edge(M,0,2,3); edge(M,1,2,3)
    for k in range(2,n-2): edge(M,k,k+1,3)
    edge(M,n-2,n-1,3); edge(M,n-2,n,3); return M
def At(n): return cycle([3]*(n+1))
def E6t():
    M=empty(7); c=0
    for a,b in [(0,1),(1,2),(0,3),(3,4),(0,5),(5,6)]: edge(M,a,b,3)
    return M
def star(m,leaves=3):
    M=empty(leaves+1)
    for k in range(1,leaves+1): edge(M,0,k,m)
    return M
def connected(M):
    n=len(M); seen={0}; st=[0]
    while st:
        a=st.pop()
        for b in range(n):
            if b not in seen and M[a][b]!=2: seen.add(b); st.append(b)
    return len(seen)==n
which=sys.argv[1]; out=[]
if which=='R3':
    for name,(p,q,r) in {'T245':(2,4,5),'T255':(2,5,5),'T335':(3,3,5),'T336':(3,3,6),'T345':(3,4,5),'T346':(3,4,6),
                         'T355':(3,5,5),'T445':(4,4,5),'T555':(5,5,5),'T25i':(2,5,INF),'T446':(4,4,6),'T356':(3,5,6)}.items():
        M=empty(3); edge(M,0,1,p); edge(M,0,2,q); edge(M,1,2,r); out.append((name,M))
    M=empty(3); edge(M,1,2,5); out.append(('A1xI2_5',M))
    M=empty(3); edge(M,1,2,6); out.append(('A1xI2_6',M))
    M=empty(3); edge(M,1,2,4); out.append(('A1xB2',M))
    M=empty(3); edge(M,1,2,3); out.append(('A1xA2',M))
    out.append(('A1x3',empty(3))); out.append(('A3',A(3))); out.append(('B3',B(3)))
    M=path([5,3]); out.append(('H3',M))
if which=='R3B':
    for (p,q,r) in [(2,4,7),(2,4,8),(2,4,10),(2,4,INF),(2,5,6),(2,5,7),(2,5,10),(2,6,INF),(2,6,7),(2,7,7),(2,8,8),(2,INF,INF),(3,3,7),(3,3,10),(3,6,6),(4,6,6),(6,6,6),(2,3,12),(2,3,20)]:
        M=empty(3); edge(M,0,1,p); edge(M,0,2,q); edge(M,1,2,r); out.append((f'T{p}_{q}_{r}'.replace('_0','_inf'),M))
if which=='R3ALL':   # all triangles a<=b<=c with entries in {2..12, inf}; argv[2]=shard, argv[3]=nshards
    vals=list(range(2,13))+[INF]; key=lambda x: 99 if x==INF else x
    trip=[t for t in itertools.combinations_with_replacement(vals,3)]
    trip=[tuple(sorted(t,key=key)) for t in trip]
    sh,ns=int(sys.argv[2]),int(sys.argv[3])
    for i,(p,q,r) in enumerate(trip):
        if i%ns!=sh: continue
        M=empty(3); edge(M,0,1,p); edge(M,0,2,q); edge(M,1,2,r)
        nm=lambda x: 'inf' if x==INF else str(x)
        out.append((f'R_{nm(p)}_{nm(q)}_{nm(r)}',M))
if which=='D2':
    M=complete(4); edge(M,0,1,5); out.append(('K4_5',M))
    M=complete(4); edge(M,0,1,6); out.append(('K4_6',M))
    M=complete(4); edge(M,0,1,5); edge(M,2,3,5); out.append(('K4_55',M))
    M=complete(4); edge(M,0,1,5); edge(M,2,3,6); out.append(('K4_56',M))
    out.append(('P454',path([4,5,4]))); out.append(('P545',path([5,4,5]))); out.append(('P555',path([5,5,5])))
    out.append(('Star555',star(5))); out.append(('C4_5555',cycle([5,5,5,5])))
    M=complete(4); edge(M,0,1,5); edge(M,0,2,4); out.append(('K4_5_4',M))   # triple {0,1,2} = (3,4,5)
    M=complete(5); edge(M,0,1,5); out.append(('K5_5',M))
    out.append(('P4545',path([4,5,4,5])))
if which=='REV':
    for n in (7,8): out.append((f'E{n}trunc',E(n)))
    out.append(('B7trunc',B(7))); out.append(('D7trunc',D(7))); out.append(('A8trunc',A(8)))
    for n in (4,5,6):
        out += [(f'A{n}t',At(n)),(f'B{n}t',Bt(n)),(f'C{n}t',Ct(n)),(f'D{n}t',Dt(n))]
    out += [('E6t',E6t()),('F4t',path([3,3,4,3]))]
    out += [('P444',path([4,4,4])),('P344',path([3,4,4])),('P4344',path([4,3,4,4])),('P3434',path([3,4,3,4])),
            ('C4_3334',cycle([3,3,3,4])),('C4_3434',cycle([3,4,3,4])),('C4_4444',cycle([4,4,4,4])),('C5_33334',cycle([3,3,3,3,4])),
            ('K4_3',complete(4)),('K4_4',complete(4,4)),('Star444',star(4)),('Pi33',path([INF,3,3])),('P4i4',path([4,INF,4])),
            ('Pi3i',path([INF,3,INF])),('K4_i',complete(4,INF)),('P3i3',path([3,INF,3])),('P34i',path([3,4,INF]))]
    random.seed(20261213); k=0
    while k<12:
        n=random.choice([4,4,5,5,6]); M=empty(n)
        for a,b in itertools.combinations(range(n),2):
            edge(M,a,b,random.choices([2,3,4,INF],[0.45,0.3,0.15,0.1])[0])
        if connected(M): out.append((f'Rand{k}_r{n}',M)); k+=1
for name,M in out: print(name,fmt(M))
