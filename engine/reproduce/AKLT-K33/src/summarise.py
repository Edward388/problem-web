#!/usr/bin/env python3
"""Summarise AKLT scan output: per class D{D}_n{n}: graphs done / total, min gap and minimisers, Q1b failures
(first excited level without a spin-1 multiplet), ground-state degeneracy != 1, saturated degeneracy counts, errors.
usage: summarise.py outdir [nshow]"""
import sys, os, glob, json, collections

outdir = sys.argv[1]; nshow = int(sys.argv[2]) if len(sys.argv) > 2 else 5
for d in sorted(glob.glob(os.path.join(outdir, "D*_n*"))):
    tot = open(os.path.join(d, "COUNT")).read().strip() if os.path.exists(os.path.join(d, "COUNT")) else "?"
    rows = []
    for f in glob.glob(os.path.join(d, "chunk_*.jsonl")):
        for l in open(f):
            try: rows.append(json.loads(l))
            except Exception: pass
    errs = [r for r in rows if "error" in r]
    ok = [r for r in rows if r.get("gap") is not None]
    gsd = [r for r in ok if r["gs_deg"] != 1]
    sat = [r for r in ok if r.get("deg_saturated")]
    fail = [r for r in ok if not r.get("S1_in_first")]
    spins = collections.Counter(tuple(sorted(r["spins_at_gap"].keys())) for r in ok)
    ok.sort(key=lambda r: r["gap"])
    print(f"== {os.path.basename(d)}: done {len(rows)}/{tot}  errors {len(errs)}  gs_deg!=1 {len(gsd)}  "
          f"saturated {len(sat)}  Q1b-fail {len(fail)}  spin-sets at gap {dict(spins)}"
          + ("  ALL.done" if os.path.exists(os.path.join(d, 'ALL.done')) else ""))
    for r in ok[:nshow]:
        print(f"   gap {r['gap']:.6f}  m={r['m']} degs={''.join(map(str, r['degs']))} spins={r['spins_at_gap']} {r['g6']}")
    if ok:
        print(f"   max gap {ok[-1]['gap']:.6f} {ok[-1]['g6']}")
    for r in fail[:nshow]:
        print(f"   Q1b-fail gap {r['gap']:.6f} spins={r['spins_at_gap']} lowM={r.get('lowest_by_M')} degs={''.join(map(str, r['degs']))} {r['g6']}")
    for r in gsd[:3]:
        print(f"   gs_deg {r['gs_deg']} {r['g6']}")
