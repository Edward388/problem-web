# LE-43: exact counterexample to the lower bound in (2) of Theorem 2 of
# H. Lyu, "Synchronization of finite-state pulse-coupled oscillators", Physica D 303 (2015) 28-38
# (DOI 10.1016/j.physd.2015.03.007; preprint arXiv:1407.1103v3).
# Model (Definition 1): G a path of m vertices, n >= 3, b(n) = floor((n-1)/2);
#   X'(v) = X(v)      if X(v) > b(n) and v is adjacent to some vertex of state b(n),
#   X'(v) = X(v) + 1  (mod n) otherwise.
# T_P(m) = maximum over all n^m initial configurations of the number of steps to reach a constant configuration.
# Theorem 2, bound (2): n (n/2 - 1 + m) <= T_P(m) <= (m - 1)(n^2/2 + 2n - 2).
# Python 3 standard library only; exact integer arithmetic (bounds compared after multiplying by 2).
import itertools, sys

def step(X, n):
    b = (n - 1) // 2
    m = len(X)
    return tuple(X[v] if (X[v] > b and any(X[w] == b for w in (v - 1, v + 1) if 0 <= w < m))
                 else (X[v] + 1) % n for v in range(m))

def sync_time_table(n, m):
    memo = {}
    for X0 in itertools.product(range(n), repeat=m):
        path = []
        X = X0
        while X not in memo and len(set(X)) > 1:
            path.append(X)
            X = step(X, n)
            if len(path) > n ** m:
                raise SystemExit("FAIL: configuration %s does not synchronise" % (X0,))
        t = memo.get(X, 0)
        for Y in reversed(path):
            t += 1
            memo[Y] = t
    return max(memo.values()) if memo else 0

fails = 0
def check(ok, msg):
    global fails
    print(("PASS " if ok else "FAIL ") + msg)
    if not ok:
        fails += 1

# 1. Hand example: n = 3, m = 2, configuration (1, 2) becomes (2, 2) in one step.
check(step((1, 2), 3) == (2, 2), "n=3 m=2: (1,2) -> (2,2), synchronised after 1 step")

# 2. Exhaustive T_P(m) and comparison with both sides of (2).
cases = [(3, range(2, 9)), (4, range(2, 9)), (5, range(2, 6)), (6, range(2, 5)), (7, [2]), (8, [2])]
for n, ms in cases:
    for m in ms:
        T = sync_time_table(n, m)
        low2 = n * (n - 2 + 2 * m)             # 2 * n (n/2 - 1 + m)
        up2 = (m - 1) * (n * n + 4 * n - 4)    # 2 * (m - 1)(n^2/2 + 2n - 2)
        rel = "<" if 2 * T < low2 else ">="
        print("n=%d m=%d T_P(m)=%d lower bound n(n/2-1+m)=%s  T_P %s bound" % (n, m, T, low2 / 2, rel))
        check(2 * T <= up2, "n=%d m=%d upper bound holds" % (n, m))
        if n == 3:
            check(T == 3 * (m - 1) and 2 * T < low2, "n=3 m=%d: T_P = 3(m-1) = %d < %s (lower bound fails)" % (m, T, low2 / 2))
        if m == 2:
            check(T == n * (n - 1) // 2 and 2 * T < low2, "n=%d m=2: T_P = n(n-1)/2 = %d < %s (lower bound fails)" % (n, T, low2 / 2))

# 3. The configuration named in the proof (one end vertex at b(n), the others at n-1), n = 6, m = 8 (Fig. 6).
def time_of(X, n):
    t = 0
    while len(set(X)) > 1:
        X = step(X, n); t += 1
    return t
t68 = time_of(tuple([2] + [5] * 7), 6)
t69 = time_of(tuple([2] + [5] * 8), 6)
check(t68 == 49 and t69 == 55, "n=6: witness (b, n-1, ..., n-1) takes %d steps on 8 vertices, %d on 9 (Fig. 6 states 60)" % (t68, t69))

print("ALL PASS" if fails == 0 else "FAILURES: %d" % fails)
sys.exit(1 if fails else 0)
