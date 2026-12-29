"""Float search (screening only, not evidence) for positive weights on D_5 reflections with
gap of B(w) attained only off the c_chi = h = 8 block. Independent check of Q9.3. Usage: python3 -I search.py"""
import numpy as np, itertools, sys, time
sys.path.insert(0, __import__('os').path.dirname(__file__))
from irreps import Irrep, D_irreps, c_chi
n = 5
blocks = []
names = None
for lam, mu in D_irreps(n):
    I = Irrep(lam, mu, n)
    R = I.reflections_D()
    if names is None: names = sorted(R)
    c = c_chi(I, R)
    if c == 0: continue
    M = np.array([[[float(1 if a == b else 0) - float(R[t][a][b]) for b in range(I.d)] for a in range(I.d)] for t in names])
    blocks.append(((lam, mu), int(c), M))
hidx = [k for k, b in enumerate(blocks) if b[1] == 8]

def mins(w):
    out = []
    for (lm, c, M) in blocks:
        B = np.tensordot(w, M, axes=1)
        out.append(np.min(np.linalg.eigvals(B).real))
    return np.array(out)

def score(w):
    m = mins(w); mh = min(m[k] for k in hidx)
    mo = min(m[k] for k in range(len(blocks)) if k not in hidx)
    ko = min((k for k in range(len(blocks)) if k not in hidx), key=lambda k: m[k])
    return mh / mo, blocks[ko][1], blocks[ko][0], mh, mo

def W(edges_plus, edges_minus, eps, a=1.0):
    w = np.full(len(names), eps)
    for k, (s, i, j) in enumerate(names):
        e = (min(i, j), max(i, j))
        if s == '+' and e in edges_plus: w[k] = a
        if s == '-' and e in edges_minus: w[k] = a
    return w

def main():
  t0 = time.time()
  best = []
  pairs = list(itertools.combinations(range(1, n + 1), 2))
  # family 1: two cliques A,B (positive inside), one cross edge (+ or -), eps elsewhere
  for A in [(1, 2), (1, 2, 3)]:
      Bv = tuple(v for v in range(1, n + 1) if v not in A)
      inside = [p for p in pairs if (p[0] in A and p[1] in A) or (p[0] in Bv and p[1] in Bv)]
      for sign in '+-':
          for eps in [0.3, 0.1, 0.03, 0.01, 0.001]:
              cross = [(A[0], Bv[0])]
              ep, em = (inside + cross, []) if sign == '+' else (inside, cross)
              r = score(W(set(ep), set(em), eps))
              print("2cliques A=%s cross%s eps=%g ratio=%.4f bestother c=%d %s mh=%.4g mo=%.4g" % (A, sign, eps, r[0], r[1], r[2], r[3], r[4]))
              best.append((r[0], ('2cl', A, sign, eps)))
  # family 2: random {1,eps} patterns
  rng = np.random.default_rng(1)
  cnt = 0
  while time.time() - t0 < 12:
      eps = [0.1, 0.01, 0.001][cnt % 3]; cnt += 1
      w = np.where(rng.random(len(names)) < rng.uniform(0.2, 0.8), 1.0, eps)
      r = score(w)
      best.append((r[0], ('rand01', tuple(w), r[1])))
  print("random 0/1 patterns tried", cnt)
  # family 3: log-uniform random + hill climb on ratio
  for trial in range(6):
      w = np.exp(rng.uniform(-5, 1, len(names)))
      r = score(w)[0]
      for it in range(150):
          w2 = w * np.exp(rng.normal(0, 0.4, len(names)))
          r2 = score(w2)[0]
          if r2 > r: w, r = w2, r2
          if time.time() - t0 > 27: break
      s = score(w)
      best.append((r, ('climb', tuple(np.round(w, 5)), s[1])))
      print("climb", trial, "ratio %.4f other c=%d %s" % (s[0], s[1], s[2]))
      if time.time() - t0 > 27: break
  best.sort(key=lambda x: -x[0])
  print("TOP:")
  for b in best[:8]: print(round(b[0], 4), b[1])

if __name__ == '__main__':
  main()
