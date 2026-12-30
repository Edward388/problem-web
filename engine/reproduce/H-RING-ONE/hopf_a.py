import sys, math; sys.path.insert(0, sys.argv[1])
from ringA import Ring, margin
from grid import points
for P in points():
    if P['idx'] not in sys.argv[2].split(','): continue
    def mg(a):
        R = Ring(dict(P, A=tuple(a * P['d'][i] * (1, 2, 0.5)[i] for i in range(3)))); return margin(R, R.equilibrium())
    lo, hi = 0.5, 20.0
    for _ in range(80):
        mid = math.sqrt(lo * hi)
        if mg(mid) < 0: lo = mid
        else: hi = mid
    print(P['idx'], 'a_H =', repr(lo))
