#!/usr/bin/env python3
"""summarize.py: summary of the gCLM continuation and spectrum output files (JSON lines).

  python3 summarize.py FILE.jsonl ...

Continuation files (betacont.py / bc.py: bc_*.jsonl; hires.py / arc.py: arc_*.jsonl): for each file, the reliable
part of the branch (both far-field tails below 1e-6, residual below 1e-10), the largest local exponent k on it
(k_max and its beta), the k = 1 crossings (smooth profiles; the first one is the stable profile P_0), and extrema of k.
Spectrum files (spec_*.jsonl from specrun.py): number of eigenvalues with positive real part for each rung n under the
two sponge settings, and the leading eigenvalue; a count is accepted only if both sponges agree.
"""
import json, sys, os
TAIL, RES = 1e-6, 1e-10
def tails(r):
    t = [r[k] for k in ('tail', 'tailL', 'tailR') if k in r]
    return max(t) if t else None
for f in sys.argv[1:]:
    R = [json.loads(l) for l in open(f) if l.strip()]
    name = os.path.basename(f)
    if name.startswith('spec_'):
        by = {}
        for r in R: by.setdefault(r['n'], []).append(r)
        for n, rs in sorted(by.items()):
            cnt = {tuple(r['sponge']): r['npos'] for r in rs}
            lead = max(rs[0]['top'], key=lambda z: z[0])
            ok = len(set(cnt.values())) == 1
            print(f"{name}: rung n={n} beta={rs[0]['beta']:.8f} unstable modes {cnt} -> {'%d' % rs[0]['npos'] if ok else 'not converged'}; leading eigenvalue {lead[0]:.4f}{'+%.4fi' % lead[1] if lead[1] else ''}")
        continue
    pts = [r for r in R if 'k' in r and 'beta' in r and not r.get('start') and not r.get('crossing') and not r.get('extremum') and not r.get('stop')]
    good = [r for r in pts if (tails(r) or 0.0) < TAIL and r.get('res', 0) < RES]
    a = next((r['a'] for r in R if 'a' in r), None); N = next((r['N'] for r in R if 'N' in r), None)
    if not good:
        print(f"{name}: a={a} N={N}: no reliable points"); continue
    km = max(good, key=lambda r: r['k'])
    bl = min(r['beta'] for r in good); bh = max(r['beta'] for r in good)
    cr = [r for r in R if r.get('crossing')]
    ex = [r for r in R if r.get('extremum')]
    print(f"{name}: a={a} N={N}: reliable beta in [{bl:.4f}, {bh:.4f}] ({len(good)}/{len(pts)} points); "
          f"k_max on it = {km['k']:.6f} at beta = {km['beta']:.4f}" + (" (at the end of the reliable range)" if km['beta'] in (bl, bh) else ""))
    for r in cr:
        t = tails(r)
        print(f"    k = 1 crossing n={r.get('n', '?')}: beta = {r['beta']:.10f}, " + ("tails not recorded" if t is None else f"tails {t:.1e}" + ("" if t < TAIL else "  (not resolved: tails above 1e-6)")))
    for r in ex:
        print(f"    extremum ({r['kind']}): beta = {r['beta']:.4f}, k = {r['k']:.5f}")
