#!/usr/bin/env python3
"""NR-W1 hardening on Kamiak: smallest index at which log-concavity of W_i can fail, over cothickenings.

Setting. N is a matroid on a small ground set E (all matroids on <= 7 elements, any rank), a = (a_e) class sizes,
N_a the parallel extension (element e replaced by a parallel class of size a_e), M = (N_a)^* (the cothickening:
graphic case = subdividing edges; N = U_{k-1,k} gives Larson's generalized theta graphs).
M has rank R = sum(a) - rk_N(E) and
    W_{R-eta}(M) = #{cyclic sets S of N_a with nullity eta}
                 = [eta = 0] + sum_{T != empty} [x^(eta + rk_N T)] prod_{e in C(T)} g_e(x) prod_{e in T - C(T)} f_e(x),
with C(T) = coloops of N|T, f_e = (1+x)^a_e - 1, g_e = f_e - a_e x (an element of S in a class with one chosen element
lies in a circuit of N_a|S iff e is not a coloop of N|T). Exact integers throughout (Python ints).
Check: N = U_{3,4}, a = (26,26,26,1) gives Larson's W_75, W_74, W_73.

Modes (each worker writes its own output file and a .done marker; restartable):
  larson K SMAX w W   : N = U_{m,k} for k = K, all m, all sorted class vectors with sum <= SMAX (worker w of W).
  base NMAX SECS w W  : random + hill-climb over all matroids N on <= NMAX elements (from the matroid_database files)
                        and class vectors, minimising the failure index; SECS seconds per worker.
Output lines: FAIL <mode> <N description> <a> R=<rank> i=<index> ratio=<W_{i-1}W_{i+1}/W_i^2>.
"""
import sys, os, itertools, random, time, lzma
from math import comb

def polymul(p, q):
    out = [0]*(len(p)+len(q)-1)
    for i, x in enumerate(p):
        if x:
            for j, y in enumerate(q): out[i+j] += x*y
    return out

class Base:
    def __init__(self, n, rank_of, label):
        self.n = n; self.label = label
        self.rk = [rank_of(S) for S in range(1 << n)]
        self.r = self.rk[(1 << n)-1]
        self.data = []
        for T in range(1, 1 << n):
            el = [e for e in range(n) if T >> e & 1]
            col = [e for e in el if self.rk[T & ~(1 << e)] < self.rk[T]]
            self.data.append((el, set(col), self.rk[T]))

def whitney_coth(B, a):
    n = B.n
    f = [[comb(x, s) for s in range(x+1)] for x in a]
    for p in f: p[0] -= 1
    g = [p[:] for p in f]
    for e in range(n):
        if len(g[e]) > 1: g[e][1] -= a[e]
    R = sum(a) - B.r
    cnt = [0]*(R+1); cnt[0] = 1
    for el, col, rT in B.data:
        p = [1]
        for e in el: p = polymul(p, g[e] if e in col else f[e])
        for eta in range(R+1):
            d = eta + rT
            if d < len(p): cnt[eta] += p[d]
    W = [0]*(R+1)
    for eta in range(R+1): W[R-eta] = cnt[eta]
    return W, R

def fails(W):
    return [i for i in range(1, len(W)-1) if W[i]*W[i] < W[i-1]*W[i+1]]

def uniform(m, k):
    return Base(k, lambda S: min(m, bin(S).count('1')), f"U{m},{k}")

def db_bases(nmax, root):
    out = []
    for n in range(1, nmax+1):
        for r in range(0, n+1):
            rr, dual = (r, 0) if r <= 4 else (n-r, 1)
            fn = os.path.join(root, f"allr{rr}n0{n}.txt.xz")
            if not os.path.exists(fn): continue
            subs = [m for m in range(1 << n) if bin(m).count('1') == rr]
            for idx, line in enumerate(lzma.open(fn, 'rt')):
                line = line.strip()
                if not line: continue
                bases = [subs[i] for i, c in enumerate(line) if c == '*']
                if dual: bases = [((1 << n)-1) & ~b for b in bases]
                out.append(Base(n, lambda S, bs=bases: max(bin(S & b).count('1') for b in bs),
                                f"n{n}r{r}#{idx}{'d' if dual else ''}"))
    return out

def main():
    mode = sys.argv[1]
    if mode == 'larson':
        K, SMAX, w, Wn, outf = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
        bases = [uniform(m, K) for m in range(1, K)]
        cnt = 0; best = None
        with open(outf + '.tmp', 'w') as fo:
            job = 0
            for s in range(K, SMAX+1):
                # sorted vectors a_1 <= ... <= a_K with sum s (uniform matroids are symmetric)
                def parts(s, k, lo):
                    if k == 1:
                        if s >= lo: yield (s,)
                        return
                    for x in range(lo, s//k + 1):
                        for rest in parts(s-x, k-1, x): yield (x,) + rest
                for a in parts(s, K, 1):
                    job += 1
                    if job % Wn != w: continue
                    for B in bases:
                        W, R = whitney_coth(B, a); cnt += 1
                        f = fails(W)
                        for i in f:
                            fo.write(f"FAIL larson {B.label} {a} R={R} i={i} r-i={R-i} "
                                     f"ratio={W[i-1]*W[i+1]/W[i]**2:.6f}\n")
                            if best is None or i < best[0]: best = (i, B.label, a, R)
            fo.write(f"SUM larson K={K} SMAX={SMAX} worker={w}/{Wn} evaluated={cnt} min_fail_index={best}\n")
        os.rename(outf + '.tmp', outf)
    elif mode == 'base':
        NMAX, SECS, w, Wn, root, outf = (int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]),
                                         sys.argv[6], sys.argv[7])
        rng = random.Random(1000 + w)
        bases = [B for B in db_bases(NMAX, root) if B.n >= 3]
        t0 = time.time(); cnt = 0; best = None; seen = set()
        with open(outf + '.tmp', 'w') as fo:
            while time.time() - t0 < SECS:
                B = rng.choice(bases)
                a = [rng.choice([1, 1, 2, rng.randint(1, 40), rng.randint(15, 45)]) for _ in range(B.n)]
                for step in range(60):
                    if sum(a) > 200: break
                    W, R = whitney_coth(B, a); cnt += 1
                    f = fails(W)
                    key = (B.label, tuple(a))
                    if f and key not in seen:
                        seen.add(key); i = f[0]
                        fo.write(f"FAIL base {B.label} {tuple(a)} R={R} i={i} r-i={R-i} all={f} "
                                 f"ratio={W[i-1]*W[i+1]/W[i]**2:.6f}\n"); fo.flush()
                        if best is None or i < best[0]: best = (i, B.label, tuple(a), R)
                    # move: if failing, try to shrink the total (lower index); else grow the largest classes
                    e = rng.randrange(B.n)
                    if f: a[e] = max(1, a[e] - rng.randint(1, 3))
                    else: a[e] = a[e] + rng.randint(1, 4) if rng.random() < 0.7 else max(1, a[e] - 1)
            fo.write(f"SUM base NMAX={NMAX} worker={w}/{Wn} evaluated={cnt} bases={len(bases)} "
                     f"distinct_failures={len(seen)} min_fail_index={best}\n")
        os.rename(outf + '.tmp', outf)

if __name__ == '__main__':
    main()
