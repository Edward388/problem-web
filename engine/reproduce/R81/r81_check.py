"""R81 numerical companion (sanity only; not part of the proof).

c = sqrt(2). Iterates the absolute-difference map T restricted to laws
X = V E with V on the lattice c^Z: in rate space it is w -> w * H_w
(w_k -> w_k H_w(k), which is again a probability sequence). A lattice
solution is a sequence with T w = (w shifted by one index), i.e.
w_{k-1} = w_k H_w(k). The bulk moves up one index per step while the
right tail 2^(-k) is inherited, so the window must be tall. Existence of
an exact solution is OPEN; this only exhibits an approximate one and
checks the identities of the theorem on it. Standard library only.
"""
import math, random

c = math.sqrt(2.0)
alpha = math.log(2.0) / math.log(c)
LO, HI, STEPS = -30, 170, 110
ks = list(range(LO, HI + 1))
n = len(ks)
f = {d: 1.0 / (1.0 + c ** d) for d in range(-n, n + 1)}

def H(w):
    nz = [(i, x) for i, x in enumerate(w) if x > 1e-300]
    return [2.0 * sum(x * f[j - i] for j, x in nz) for i in range(n)]

# start: rate weights ~ 2^(-k) on the right, fast decay on the left
w = [2.0 ** (-k) * math.exp(-c ** (-k)) for k in ks]
z = sum(w); w = [x / z for x in w]
for step in range(STEPS):
    h = H(w)
    prev = w
    w = [x * y for x, y in zip(w, h)]
    z = sum(w); w = [x / z for x in w]

h = H(w)
mode = max(range(n), key=lambda i: w[i])
band = [i for i in range(1, n - 40) if w[i] > 1e-10 * w[mode]]
rel = max(abs(w[i - 1] - w[i] * h[i]) / w[i - 1] for i in band)
print("c = sqrt 2, alpha =", round(alpha, 6), "; window k in [%d, %d]; %d steps; mode at k = %d" % (LO, HI, STEPS, ks[mode]))
print("relative residual of w_{k-1} = w_k H_w(k) on the bulk (w_k > 1e-10 max): %.2e" % rel)
sh = [w[mode + d] / w[mode] for d in range(-3, 4)]
print("shape around the mode:", ["%.4f" % x for x in sh])
conc = all(math.log(w[i+1]) + math.log(w[i-1]) - 2*math.log(w[i]) < 0 for i in band[1:-1])
print("C1 check: strictly log-concave on the bulk:", conc)
b = [2.0 ** (k - ks[mode]) * x for k, x in zip(ks, w)]
print("C2 check: 2^(k-mode) w_k at k - mode = 0, 5, 10, 20, 40:",
      ["%.8f" % b[mode + d] for d in (0, 5, 10, 20, 40)])
print("C2 check: 2^k w_k increasing on [mode-10, mode+40]:", all(b[i+1] > b[i] for i in range(mode - 10, mode + 40)))
# rescale so that the mode sits at k = 0 for the X-level checks
ks0 = [k - ks[mode] for k in ks]
print("C3 check: sum w_k c^(1.5 k) over k < 60 (mode shifted to 0; terms decay like 0.84^k) = %.6f" % sum(x * c ** (1.5 * k) for k, x in zip(ks0, w) if k < 60))
def complex_log(z):
    return complex(math.log(abs(z)), math.atan2(z.imag, z.real))
def lgamma_c(z):
    acc = 0j
    for r in range(20):
        acc -= complex_log(z + r)
    zz = z + 20
    return acc + (zz - 0.5) * complex_log(zz) - zz + 0.5 * math.log(2 * math.pi) + 1 / (12 * zz) - 1 / (360 * zz ** 3)
g1 = lgamma_c(complex(alpha, -2 * math.pi / math.log(c)))
print("C4 check: |Gamma(alpha - 2 pi i/ln c)| / Gamma(alpha) = exp(%.3f): nonzero, so P is not constant (amplitude tiny)" % (g1.real - math.lgamma(alpha)))
sup = [(k, x) for k, x in zip(ks0, w) if x > 1e-300 and k < 60]
def tail_diff(t):
    s = 0.0
    for i, a in sup:
        ai = c ** i
        for j, bb in sup:
            aj = c ** j
            s += a * bb * (ai / (ai + aj) * math.exp(-t / ai) + aj / (ai + aj) * math.exp(-t / aj))
    return s
def tail_cX(t):
    return sum(x * math.exp(-t / c ** (k + 1)) for k, x in sup)
for t in (0.3, 1.0, 3.0, 10.0):
    print("C5 check: t = %5.1f  P(|Y1-Y2|>t) = %.9f  P(cX>t) = %.9f" % (t, tail_diff(t), tail_cX(t)))
random.seed(1)
cum = []; s = 0.0
for k, x in sup:
    s += x; cum.append(s)
def samp():
    u = random.random() * s
    lo, hi = 0, len(sup) - 1
    while lo < hi:
        mid = (lo + hi) // 2
        if cum[mid] < u: lo = mid + 1
        else: hi = mid
    return c ** sup[lo][0] * random.expovariate(1.0)
M = 100000
cnt = sum(1 for _ in range(M) if abs(samp() - samp()) > 1.0)
print("C5 Monte Carlo (%d pairs, seed 1): P(|Y1-Y2|>1) = %.4f; exact P(cX>1) = %.4f" % (M, cnt / M, tail_cX(1.0)))
print("ALL DONE")
