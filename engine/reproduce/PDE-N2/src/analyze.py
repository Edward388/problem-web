"""Summarise out/k_a*_N*.jsonl: rung positions beta_n (k = 2n+1), resolution difference, pole fit."""
import json, glob, numpy as np, sys
from scipy.optimize import least_squares
rows = {}
stops = {}
for f in sorted(glob.glob('out/k_a*_N*.jsonl')):
    for line in open(f):
        r = json.loads(line)
        if 'k' in r:
            rows.setdefault((round(r['a'], 3), r['N']), []).append(r)
        else:
            stops.setdefault((round(r.get('a', 0), 3), r['N']), []).append(r)
res = {}
for (a, N), rs in sorted(rows.items()):
    d = {}
    for r in rs:
        d[round(r['k'], 6)] = r
    ks = sorted(d)
    rung = {int(round(k)): d[k]['beta'] for k in ks if abs(k - round(k)) < 1e-9 and round(k) % 2 == 1}
    res[(a, N)] = dict(kmin=ks[0], kmax=ks[-1], bmin=min(d[k]['beta'] for k in ks), bmax=max(d[k]['beta'] for k in ks),
                       rung=rung, curve=[(k, d[k]['beta'], d[k]['minvel'], d[k]['res']) for k in ks])
def polefit(ks, bs):
    ks, bs = np.array(ks, float), np.array(bs, float)
    f = lambda p: p[0] + p[1] / (bs - p[2]) - ks
    p0 = [0.0, 1.0, bs.min() - 0.05]
    s = least_squares(f, p0)
    return s.x, np.abs(s.fun).max()
out = []
for a in sorted({a for a, N in res}):
    lo, hi = res.get((a, 1024)), res.get((a, 2048))
    line = dict(a=a)
    for tag, R in [('lo', lo), ('hi', hi)]:
        if R is None: continue
        line[tag + '_krange'] = (round(R['kmin'], 3), round(R['kmax'], 3))
        line[tag + '_brange'] = (round(R['bmin'], 6), round(R['bmax'], 6))
        line[tag + '_rung'] = {k: round(v, 7) for k, v in R['rung'].items()}
    if lo and hi:
        common = sorted(set(lo['rung']) & set(hi['rung']))
        line['rung_diff'] = {k: float('%.1e' % abs(lo['rung'][k] - hi['rung'][k])) for k in common}
        cv = [(k, b) for k, b, mv, rr in hi['curve'] if k >= 5]
        if len(cv) > 5:
            p, err = polefit(*zip(*cv))
            line['pole_fit_k>=5'] = dict(c=round(p[0], 4), D=round(p[1], 4), beta_inf=round(p[2], 5), maxerr=float('%.1e' % err))
        cv = [(k, b) for k, b, mv, rr in hi['curve'] if k >= 10]
        if len(cv) > 5:
            p, err = polefit(*zip(*cv))
            line['pole_fit_k>=10'] = dict(c=round(p[0], 4), D=round(p[1], 4), beta_inf=round(p[2], 5), maxerr=float('%.1e' % err))
    line['stops'] = [(s.get('stop_k'), s.get('fail_a'), s.get('reason'), s['N']) for s in stops.get((a, 1024), []) + stops.get((a, 2048), [])]
    out.append(line)
    print(json.dumps(line))
json.dump({str(k): v for k, v in res.items()}, open('summary_raw.json', 'w'), default=str)
