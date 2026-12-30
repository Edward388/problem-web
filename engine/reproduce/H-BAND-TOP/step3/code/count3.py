# Three-way counts for step 3 (rule of PREDICTION.md Sec. 2). Usage: count3.py outdir > COUNTS.txt
import json, sys, glob, collections, os
D = sys.argv[1]
def load(f): return [json.loads(l) for l in open(os.path.join(D, f)) if l.strip()]
media = {}   # key -> dict(grp, fam, src, runs{(code,res):rec})
INVALID = {('nm_all.jsonl', i) for i in (4, 5, 6, 7, 12, 13, 14, 15)}   # NM bug: per-segment strengths broke the point-group symmetry
def add(setfile, verfiles):
    src = load(setfile)
    runs = collections.defaultdict(dict)
    for vf in verfiles:
        if not os.path.exists(os.path.join(D, vf)): continue
        for r in load(vf):
            if r.get('set') != setfile: continue
            k = (r['code'], r['res']); old = runs[r['idx']].get(k)
            if old is None or old.get('verdict') == 'failed': runs[r['idx']][k] = r
    for i, rec in enumerate(src):
        key = json.dumps(rec['med'], sort_keys=True)
        tag = 'invalid' if (setfile, i) in INVALID else 'valid'
        if key in media and tag == 'valid' and media[key]['tag'] == 'valid':
            for k, v in runs[i].items():
                if k not in media[key]['runs'] or media[key]['runs'][k].get('verdict') == 'failed': media[key]['runs'][k] = v
            continue
        if i in runs: media[key] = dict(grp=rec['grp'], fam=rec['fam'], src='%s:%d' % (setfile, i), tag=tag, runs=dict(runs[i]))
add('cand_pos.jsonl', ['verify_pos.jsonl', 'verify_pos_rerun.jsonl'])
add('nm_all.jsonl', ['verify_nm.jsonl'])
add('nm2_all.jsonl', ['verify_nm2.jsonl'])
add('nm3_all.jsonl', ['verify_nm3.jsonl'])
add('vset.jsonl', ['verify_vset.jsonl', 'verify_vset_rerun.jsonl'])
cnt = collections.Counter(); und = []; inval = []; maxmargin = 0.0; maxsym = 0.0; locs = collections.Counter()
for key, m in media.items():
    if m['tag'] == 'invalid': inval.append(m['src']); continue
    R = m['runs']; vs = [r.get('verdict') for r in R.values()]
    for r in R.values():
        if r.get('verdict') != 'failed':
            maxmargin = max(maxmargin, r['margin']); maxsym = max(maxsym, r.get('symerr', 0.0))
    if len(R) < 4 or 'failed' in vs: v = 'undecided'
    elif all(x == 'no' for x in vs): v = 'no'
    elif any(x == 'no' for x in vs): v = 'undecided'
    else: v = 'yes'
    if v == 'undecided': und.append((m['src'], m['grp'], m['fam'], {'%s%d' % k: r.get('verdict') for k, r in R.items()}))
    cnt[(m['grp'], m['fam'], v)] += 1
    hi = [r for (c, res), r in R.items() if r.get('verdict') != 'failed' and res in (12, 80, 72)]
    for r in hi: locs[(m['grp'], 'M' if r['grp'] == 'p4' and abs(r['kstar'][0]-3.14159) < 1e-3 and abs(r['kstar'][1]-3.14159) < 1e-3 else ('K' if r['grp'] == 'p6' and abs(r['kstar'][0]-2.0944) < 1e-3 else 'other S_G'))] += 1
tot = collections.Counter()
for (g, f, v), n in sorted(cnt.items()):
    print('COUNT', g, f, v, n); tot[(g, v)] += n
for g in ('p4', 'p6'):
    print('TOTAL', g, 'yes', tot[(g, 'yes')], 'no', tot[(g, 'no')], 'undecided', tot[(g, 'undecided')])
print('LOCATIONS (high-resolution runs)', dict(locs))
print('INVALID (excluded, symmetry broken by NM bug):', inval)
for u in und: print('UNDECIDED', u)
print('PRED U4_p4_no =', tot[('p4', 'no')]); print('PRED U4_p6_no =', tot[('p6', 'no')])
print('PRED U4_yes =', tot[('p4', 'yes')] + tot[('p6', 'yes')]); print('PRED U4_max_margin =', '%.3e' % maxmargin); print('PRED U4_max_symerr =', '%.2e' % maxsym)
K = {}
for f in ('kron_p4', 'kron_p6', 'kronnm_p4', 'kronnm_p6'):
    L = load(f + '.jsonl'); c = collections.Counter(r['verdict'] for r in L); K[f] = c
    print('KRON', f, len(L), dict(c), 'max marginA %.2e max marginB %.2e max relAB %.2e max gridrel %.2e' % (max(r['marginA'] for r in L), max(r['marginB'] for r in L), max(r['relAB'] for r in L), max(r['gridrel'] for r in L)))
print('PRED K_no =', sum(c['no'] for c in K.values())); print('PRED K_yes =', sum(c['yes'] for c in K.values()))
F = load('fold2_B40.jsonl'); print('FOLD2 (screen level, code B N=40 only)', len(F), dict(collections.Counter(r['verdict'] for r in F)))
nu = tot[('p4', 'undecided')] + tot[('p6', 'undecided')] + sum(c['undecided'] for c in K.values())
print('UNDECIDED U4_p4_no =', tot[('p4', 'undecided')]); print('UNDECIDED U4_p6_no =', tot[('p6', 'undecided')]); print('UNDECIDED U4_yes =', tot[('p4', 'undecided')] + tot[('p6', 'undecided')])
print('UNDECIDED U4_max_margin = 0'); print('UNDECIDED U4_max_symerr = 0')
print('UNDECIDED K_no =', sum(c['undecided'] for c in K.values())); print('UNDECIDED K_yes =', sum(c['undecided'] for c in K.values()))
print('UNDECIDED total =', nu)
