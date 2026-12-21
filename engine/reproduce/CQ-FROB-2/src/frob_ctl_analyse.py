"""Analysis of the FROB control sample (jobs 32165612/13; outputs wells/FROB/out/ctl_*.txt), per FROB THEORY sec. 4 round-10 plan:
p-rank-0 primes per isogeny class (RM) / per curve (ExE, labels BE...), bins (30,100], (100,1000], (1000,20000], Poisson MLE of beta (rate c p^-beta)."""
import glob, collections, math, sys
d = sys.argv[1]
done = [f for f in glob.glob(d + '/ctl_[0-9]*.txt') if 'ALL DONE' in open(f).read()]
print("ctl files", len(glob.glob(d + '/ctl_[0-9]*.txt')), "with ALL DONE", len(done))
cls = {'RM': collections.defaultdict(set), 'ExE': collections.defaultdict(set)}
nonord = {'RM': collections.defaultdict(set), 'ExE': collections.defaultdict(set)}
for f in done:
    for line in open(f):
        w = line.split()
        if w[:1] == ['PRANK0']:
            lab = w[1]; typ = 'ExE' if lab.startswith('BE') else 'RM'; key = lab if typ == 'ExE' else lab.rsplit('.', 2)[0]
            cls[typ][key].update(int(x) for x in w[3:])
        if w[:1] == ['NONORD']:
            lab = w[1]; typ = 'ExE' if lab.startswith('BE') else 'RM'; key = lab if typ == 'ExE' else lab.rsplit('.', 2)[0]
            nonord[typ][key].update(int(x) for x in w[4:])
pr = [p for p in range(3, 20001) if all(p % q for q in range(2, int(p ** .5) + 1))]
bins = [(30, 100), (100, 1000), (1000, 20000)]
def fit(c):
    N = len(c); obs = [sum(1 for h in c.values() for p in h if lo < p <= hi) for lo, hi in bins]
    S = lambda b, lo, hi: sum(p ** -b for p in pr if lo < p <= hi); res = []
    for k in range(30, 260):
        b = k / 100; s = [S(b, lo, hi) for lo, hi in bins]; cc = sum(obs) / (N * sum(s))
        res.append((sum(o * math.log(N * cc * x) - N * cc * x for o, x in zip(obs, s) if x > 0), b))
    m = max(res); ci = [b for l, b in res if l > m[0] - 1.92]
    return N, obs, m[1], ci[0], ci[-1]
for typ in ('RM', 'ExE'):
    N, obs, b, lo, hi = fit(cls[typ])
    print(f"{typ}: units {N}, p-rank-0 hits per bin {obs}, per unit in (1000,20000] {obs[2]/N:.3f}, MLE beta {b} 95% [{lo}, {hi}]")
    n2 = sum(1 for h in nonord[typ].values() for p in h if 1000 < p <= 20000)
    print(f"   non-ordinary per unit in (1000,20000]: {n2/max(1,len(nonord[typ])):.2f} (units {len(nonord[typ])})")
