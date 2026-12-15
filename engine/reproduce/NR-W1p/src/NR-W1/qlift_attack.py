#!/usr/bin/env python3
"""NR-W1 clause (a) attack: iterated q-lifts (Whittle 1989) of Larson's G_t.
Divoux-Lowen-Wang (arXiv:2607.22515, Lemma 4.1, = Bonin-Qin Lemma 4): for a simple F_q-representable matroid M of
rank r, any q-lift M' is simple, F_q-representable, of rank r+1, and W_i(M') = q^i W_i(M) + W_{i-1}(M) (1 <= i <= r+1).
G_t is graphic (regular), so it is F_q-representable for every q, and so is every iterated q-lift.
Each lift raises the rank by one and keeps the failure index, so after enough lifts the failure is in the lower half.
Usage: python3 qlift_attack.py [t] [q] [maxlifts]      exact integers."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from whitney import whitney
t = int(sys.argv[1]) if len(sys.argv) > 1 else 26
q = int(sys.argv[2]) if len(sys.argv) > 2 else 2
K = int(sys.argv[3]) if len(sys.argv) > 3 else 80
W, r = whitney((t, t, t, 1), 3)
n = 3*t + 1
def fails(W): return [i for i in range(1, len(W)-1) if W[i]*W[i] < W[i-1]*W[i+1]]
first = None
for k in range(0, K+1):
    R = len(W)-1; f = fails(W); low = [i for i in f if 2*i <= R]
    if k % 8 == 0 or low:
        print(f"lifts={k:3d} rank={R:3d} |E|={n} failures={f} lower-half failures={low}")
    if low and first is None:
        first = (k, R, n, low)
        i = low[0]
        print(f"  FIRST lower-half failure: i={i}, W_(i-1)*W_(i+1) / W_i^2 = {W[i-1]*W[i+1]/W[i]**2:.6f}")
        print(f"  W_(i-1), W_i, W_(i+1) digits: {len(str(W[i-1]))}, {len(str(W[i]))}, {len(str(W[i+1]))}")
        break
    W = [W[0]] + [q**i*W[i] + W[i-1] for i in range(1, R+1)] + [W[R]]
    n = q*n + 1
print("result:", first)
