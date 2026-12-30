# Step 3 screening (code A, plane waves, low resolution Rc=5, coarse IBZ grid M=8) + adversarial Nelder-Mead.
# Usage: screen.py codedir group family mode arg budget out.jsonl
#   mode 'enum' arg=start index (W/S: network x parameter list); mode 'rand' arg=seed (R/P); mode 'nm' arg=line number of a screened medium to optimise
import sys, json, time; sys.path.insert(0, sys.argv[1]); import numpy as np, cont
from scipy.optimize import minimize
t0 = time.time(); g, fam, mode, arg, budget, outp = sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5], float(sys.argv[6]), sys.argv[7]
Gd = cont.group(g); P, onb = cont.grid(Gd, 8)
def relD(med, Rc=(7 if mode == 'nm' else 5), Nf=128):
    pw = cont.PW(Gd, med, Rc, Nf); e = np.array([pw.eig(k)[0] for k in P])
    bw = e.max() - e.min(); return float((e[~onb].max() - e[onb].max())/bw), float(e.max()), P[int(e.argmax())].tolist()
def nets():
    L = [json.loads(l) for l in open(sys.argv[1] + '/../../step2/out/fineA.jsonl')]
    L = [r for r in L if r['grp'] == g]; L.sort(key=lambda r: -r['gridrel']); seen = []; out = []
    for r in L:
        if r['sub'] in seen: continue
        seen.append(r['sub']); out.append((r['sub'], r['w']))
        if len(out) == 4: break
    sk = ['21', '31', '32'] if g == 'p4' else ['21', '31']
    for s in sk:
        if s not in seen: out.append((s, [1.0]))
    return out
def segs_of(sub, w):
    reps = [(int(s[0]), int(s[1])) for s in sub.split(',')]; wm = max(w); S = []
    for r, x in zip(reps, w):
        for v in cont.orbit(Gd, r): S.append((list(v), x/wm))
    return S
def enum_list():
    L = []
    for sub, w in nets():
        sg = segs_of(sub, w)
        if fam == 'W':
            for A in (30, 100):
                for R in (10, 30): L.append(dict(kind='W', net=sub, segs=sg, Acon=A, Rcon=R, w=0.05, r=0.1))
        else:
            for V0 in (100, 300): L.append(dict(kind='S', net=sub, segs=sg, V0=V0, Dw=V0/2, w=0.05, r=0.1))
    return L
def rand_med(rng):
    Br = Gd['Brec']; cands = [(m, n) for m in range(0, 4) for n in range(-3, 4) if 0 < np.linalg.norm(Br @ np.array([m, n], float)) <= 3*np.linalg.norm(Br[:, 0]) + 1e-9]
    if fam == 'R':
        op = 'TM' if rng.random() < 0.5 else 'SCH'
        pick = lambda: [(int(m), int(n), float(rng.normal())) for m, n in [cands[i] for i in rng.choice(len(cands), size=5, replace=False)]]
        if op == 'TM': return dict(kind='R', op=op, sig=float(rng.choice([1.0, 2.0])), ta=pick(), tr=pick())
        return dict(kind='R', op=op, amp=float(rng.choice([20.0, 80.0])), ta=pick())
    op = 'TM' if rng.random() < 0.5 else 'SCH'; nd = int(rng.integers(1, 4)); Am = Gd['A']
    disks = [((rng.random(2) @ Am).tolist() + [float(rng.uniform(0.05, 0.3))]) for _ in range(nd)]
    if op == 'TM': vals = [[float(10**rng.uniform(np.log10(0.05), np.log10(20))), float(10**rng.uniform(np.log10(0.05), np.log10(20)))] for _ in range(nd)]
    else: vals = [[float(rng.uniform(-80, 80))] for _ in range(nd)]
    return dict(kind='P', op=op, disks=[list(map(float, d)) for d in disks], vals=vals)
out = open(outp, 'a'); n = 0
if mode == 'enum':
    L = enum_list(); i = int(arg)
    while i < len(L) and (i == int(arg) or time.time()-t0 < budget):
        r, mx, km = relD(L[i]); out.write(json.dumps(dict(grp=g, fam=fam, i=i, relD=r, max=mx, kmax=km, med=L[i])) + '\n'); out.flush(); i += 1; n += 1
    print('NEXT', i, 'of', len(L))
elif mode == 'rand':
    rng = np.random.default_rng(int(arg)); 
    while time.time()-t0 < budget:
        m = rand_med(rng); r, mx, km = relD(m); out.write(json.dumps(dict(grp=g, fam=fam, seed=int(arg), relD=r, max=mx, kmax=km, med=m)) + '\n'); out.flush(); n += 1
else:   # nm: optimise continuous parameters of medium in line arg of file sys.argv[8]
    src = [json.loads(l) for l in open(sys.argv[8])]; rec = sorted(src, key=lambda r: -r['relD'])[int(arg)]; m0 = rec['med']
    OG = []
    if m0['kind'] in ('W', 'S'):
        for s in m0['net'].split(','):
            orb = [tuple(v) for v in cont.orbit(Gd, (int(s[0]), int(s[1])))]
            OG.append([i for i, sg in enumerate(m0['segs']) if tuple(sg[0]) in orb])
        assert sorted(i for grp_ in OG for i in grp_) == list(range(len(m0['segs'])))
    def pack(m):
        if m['kind'] == 'W': return np.r_[np.log([m['Acon'], m['Rcon'], m['w'], m['r']]), [np.log(m['segs'][grp_[0]][1]) for grp_ in OG]]
        if m['kind'] == 'S': return np.r_[np.log([m['V0'], m['Dw'], m['w'], m['r']]), [np.log(m['segs'][grp_[0]][1]) for grp_ in OG]]
        if m['kind'] == 'R': return np.r_[[t[2] for t in m['ta']], [t[2] for t in m.get('tr', [])], [m.get('sig', m.get('amp', 1.0))]]
        return np.r_[[c for d in m['disks'] for c in d], [np.log(v[0]) if m['op'] == 'TM' else v[0] for v in m['vals']], [np.log(v[1]) for v in m['vals'] if m['op'] == 'TM']]
    def unpack(x):
        m = json.loads(json.dumps(m0))
        if m['kind'] in ('W', 'S'):
            e = np.exp(np.clip(x, -8, 8)); keys = ['Acon', 'Rcon'] if m['kind'] == 'W' else ['V0', 'Dw']
            m[keys[0]] = float(min(e[0], 300 if m['kind'] == 'W' else 400)); m[keys[1]] = float(min(e[1], 100 if m['kind'] == 'W' else 400)); m['w'] = float(np.clip(e[2], 0.02, 0.15)); m['r'] = float(np.clip(e[3], 0.03, 0.3))
            segs = [list(s) for s in m['segs']]
            for grp_, v in zip(OG, e[4:]):
                for i_ in grp_: segs[i_][1] = float(min(1.0, v))   # one strength per point-group orbit (keeps G-invariance)
            m['segs'] = segs
        elif m['kind'] == 'R':
            na = len(m['ta']); m['ta'] = [[t[0], t[1], float(v)] for t, v in zip(m['ta'], x[:na])]
            if 'tr' in m: m['tr'] = [[t[0], t[1], float(v)] for t, v in zip(m['tr'], x[na:na+len(m['tr'])])]
            if 'sig' in m: m['sig'] = float(np.clip(x[-1], 0, 2.5))
            else: m['amp'] = float(np.clip(x[-1], 0, 120))
        else:
            nd = len(m['disks']); D = x[:3*nd].reshape(nd, 3); m['disks'] = [[float(d[0]), float(d[1]), float(np.clip(d[2], 0.03, 0.35))] for d in D]
            rest = x[3*nd:]
            if m['op'] == 'TM': m['vals'] = [[float(np.exp(np.clip(rest[i], -3.5, 3.5))), float(np.exp(np.clip(rest[nd+i], -3.5, 3.5)))] for i in range(nd)]
            else: m['vals'] = [[float(np.clip(rest[i], -120, 120))] for i in range(nd)]
        return m
    best = [rec['relD'], m0]
    s_ = (np.arange(64)/64); S_, T_ = np.meshgrid(s_, s_, indexing='ij'); Xs = np.c_[S_.ravel(), T_.ravel()] @ Gd['A']
    def contrast(m):
        a, rho, Vv = cont.make_eval(Gd, m)(Xs); return max(a.max()/a.min(), rho.max()/rho.min())
    def obj(x):
        if time.time()-t0 > budget: return 1.0
        m = unpack(x)
        if contrast(m) > 1e3: return 1.0   # stay in the planned family (contrast at most 1e3)
        r = relD(m)[0]
        if r > best[0]: best[0], best[1] = r, m
        return -r
    minimize(obj, pack(m0), method='Nelder-Mead', options={'maxfev': 10000, 'xatol': 1e-4, 'fatol': 1e-7})
    r, mx, km = relD(best[1]); out.write(json.dumps(dict(grp=g, fam=fam, nm_from=int(arg), relD0=rec['relD'], relD=r, max=mx, kmax=km, med=best[1])) + '\n')
    print('NM', g, fam, arg, rec['relD'], '->', r)
print('evals', n, 't', round(time.time()-t0, 1))
