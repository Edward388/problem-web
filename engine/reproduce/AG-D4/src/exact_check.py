"""exact_check.py: exact (integer arithmetic, no floating point, no hashing of vectors) check of the AG-D4
failure witnesses, independent of klzg.c.

Usage:
  python3 exact_check.py F1 M B    family F1(M) in W(2,B,M): nodes r=0, s=1, t=2 with m(r,s)=2, m(r,t)=B, m(s,t)=M;
                                   v = D_5^s r D_{M-2}^t (length M+4), u = D_{M-3}^s (length M-3).  B = inf allowed.
  python3 exact_check.py H3        H3 = W(2,3,5): u = s1 s3, v = 2132132132132 (1-based labels as in klzg.c).
Prints Z_{u,v}, whether Z equals the rank-generating function of [u,v], the first index i with z_i^2 < z_{i-1} z_{i+1},
and P_{e,v}.  Requires kl2.py and klideal.py in the same folder.
"""
import sys, time
from kl2 import compute2, Zof
from klideal import M3, lc, INF
def alt(x, y, k): return tuple(x if i % 2 == 0 else y for i in range(k))
def first_bad(z):
    for i in range(1, len(z) - 1):
        if z[i] * z[i] < z[i - 1] * z[i + 1]: return i
    return None
def lab(x): return INF if x in ('inf', '0') else int(x)
t0 = time.time()
if sys.argv[1] == 'F1':
    m, b = int(sys.argv[2]), lab(sys.argv[3])
    s, t, r = 1, 2, 0
    M = M3(2, b, m)                     # m(r,s)=2, m(r,t)=b, m(s,t)=m
    v = alt(s, t, 5) + (r,) + alt(t, s, m - 2); u = alt(s, t, m - 3)
    name = f"F1(m={m}) in W(2,{sys.argv[3]},{m})"
    show = lambda w: ','.join(str({1: 's', 2: 't', 0: 'r'}[x]) for x in w)
elif sys.argv[1] == 'H3':
    # klzg.c matrix 1,2,3/2,1,5/3,5,1 : m12=2, m13=3, m23=5 ; here 0-based nodes 0,1,2 = klzg 1,2,3
    M = M3(2, 3, 5)
    u = (0, 2); v = tuple(int(c) - 1 for c in "2132132132132")
    name = "H3 = W(2,3,5)"
    show = lambda w: ','.join(str(x + 1) for x in w)
else:
    sys.exit(__doc__)
D = compute2(M, v); C = D['C']
vi = D['idx'][C.key(v)]; ui = D['idx'][C.key(u)]
assert ui in D['leq'][vi], "u is not below v"
z, rk = Zof(D, ui, vi)
i = first_bad(z)
print(name)
print("  u =", show(u), " length", len(u))
print("  v =", show(v), " length", len(v), " |[e,v]| =", len(D['E']))
print("  Z_{u,v} =", z)
print("  Z equals rank-generating function of [u,v]:", z == rk)
print("  log-concave:", lc(z), "" if i is None else f"; first failure at index {i}: {z[i]}^2 = {z[i]**2} < {z[i-1]}*{z[i+1]} = {z[i-1]*z[i+1]}")
print("  P_{e,v} =", D['P'][vi][0])
print("  time %.1fs" % (time.time() - t0))
