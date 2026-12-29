"""Refine the best float candidate for 'c=12 block strictly attains the gap' and round to rationals.
Usage: python3 -I refine12.py  -> writes cand12.json"""
import numpy as np, json, time, sys
sys.path.insert(0, __import__('os').path.dirname(__file__))
from search import blocks, names, mins
from fractions import Fraction as F
k12 = [k for k, b in enumerate(blocks) if b[1] == 12][0]
def s12(w):
    m = mins(w); j = min((k for k in range(len(blocks)) if k != k12), key=lambda k: m[k])
    return m[j] / m[k12], blocks[j][1], m
w = np.array([5.161, 0.00994, 0.5809, 4.488, 0.005603, 0.05461, 0.0697, 6.52, 0.9655, 9.42, 3.669, 0.1095, 0.08608, 0.001648, 3.627, 0.8614, 0.01331, 0.3114, 4.164, 1.582])
rng = np.random.default_rng(7); r = s12(w)[0]; t0 = time.time()
while time.time() - t0 < 20:
    w2 = w * np.exp(rng.normal(0, 0.15, len(w)))
    r2 = s12(w2)[0]
    if r2 > r: w, r = w2, r2
w = w / w.max() * 10
print("refined float ratio", r)
# round to rationals with 2 significant digits, keep positive
def rd(x):
    e = int(np.floor(np.log10(x))) - 1
    return F(int(round(x / 10 ** e)), 1) * (F(10) ** e)
wq = [rd(x) for x in w]
rq = s12(np.array([float(x) for x in wq]))
print("rounded ratio", rq[0], "runner-up c", rq[1])
print("block mins (float):", [(blocks[k][1], round(float(rq[2][k]), 5)) for k in range(len(blocks))])
json.dump({"names": [list(n) for n in names], "w": [str(x) for x in wq]}, open(__import__('os').path.join(__import__('os').path.dirname(__file__) or '.', 'cand12.json'), 'w'), indent=1)
