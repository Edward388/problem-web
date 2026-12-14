# exact Coxeter word machinery: element = lexmin reduced word in its braid class (Matsumoto + Tits)
INF=10**9
def M3(a,b,c):
    # nodes 0,1,2 ; a=m01, b=m02, c=m12
    M=[[1,a,b],[a,1,c],[b,c,1]]; return M
def lc(z):
    z=list(z)
    while z and z[0]==0: z.pop(0)
    while z and z[-1]==0: z.pop()
    if any(x==0 for x in z): return False
    return all(z[i]*z[i]>=z[i-1]*z[i+1] for i in range(1,len(z)-1))
class Cox:
    def __init__(s,M):
        s.M=M; s.n=len(M); s.cache={}
        s.braids=[]
        for i in range(s.n):
            for j in range(s.n):
                if i!=j and M[i][j]<INF:
                    m=M[i][j]; s.braids.append((tuple(i if k%2==0 else j for k in range(m)), tuple(j if k%2==0 else i for k in range(m))))
    def closure(s,w):
        w=tuple(w)
        if w in s.cache: return s.cache[w]
        S={w}; st=[w]; red=True
        while st:
            x=st.pop()
            for k in range(len(x)-1):
                if x[k]==x[k+1]: red=False
            for a,b in s.braids:
                L=len(a)
                for k in range(len(x)-L+1):
                    if x[k:k+L]==a:
                        y=x[:k]+b+x[k+L:]
                        if y not in S: S.add(y); st.append(y)
        res=(red,S)
        for y in S: s.cache[y]=res
        return res
    def key(s,w):
        red,S=s.closure(w)
        return min(S) if red else None
