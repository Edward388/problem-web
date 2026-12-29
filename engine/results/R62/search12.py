"""Float screening: positive weights on D_5 reflections where the c_chi = 12 block ((3),(2)) attains the
gap strictly below every other non-trivial block (incl. c = h = 8). Usage: python3 -I search12.py [seed]"""
import numpy as np, sys, time, itertools
sys.path.insert(0, __import__('os').path.dirname(__file__))
from search import blocks, names, mins, W
k12 = [k for k, b in enumerate(blocks) if b[1] == 12][0]
def s12(w):
    m = mins(w); others = [m[k] for k in range(len(blocks)) if k != k12]
    j = min((k for k in range(len(blocks)) if k != k12), key=lambda k: m[k])
    return min(others) / m[k12], blocks[j][1], m
seed = int(sys.argv[1]) if len(sys.argv) > 1 else 2
rng = np.random.default_rng(seed); t0 = time.time(); res = []
# structured: weights 1 on a signed graph, eps elsewhere, all 2^20 too many -> random patterns + climbs
while time.time() - t0 < 25:
    w = np.exp(rng.uniform(-4, 1, len(names)))
    r = s12(w)[0]
    for it in range(120):
        w2 = w * np.exp(rng.normal(0, 0.5, len(names)))
        r2 = s12(w2)[0]
        if r2 > r: w, r = w2, r2
        if time.time() - t0 > 25: break
    rr = s12(w); res.append((rr[0], rr[1], w))
    print("climb ratio(min others / m12) = %.4f  runner-up c=%d" % (rr[0], rr[1]), flush=True)
res.sort(key=lambda x: -x[0])
print("BEST", res[0][0], res[0][1]); print("w =", [float('%.4g' % x) for x in res[0][2]])
print("names", names)
