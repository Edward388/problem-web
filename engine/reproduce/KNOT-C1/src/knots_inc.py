#!/usr/bin/env python3
"""Incremental, resumable version of knots_c1c2.py (window 6): same per-knot fields (one() is imported unchanged),
written and flushed one knot at a time, a 120 s cap per knot (recorded as err: timeout), and names already in the
output skipped, so a job that hits its time limit keeps everything done so far.
  python knots_inc.py NPROC out.jsonl
"""
import json, os, sys, signal
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from knots_c1c2 import one
from database_knotinfo import link_list

def capped(row):
    def h(*a): raise TimeoutError("timeout")
    signal.signal(signal.SIGALRM, h); signal.alarm(120)
    try: return one(row)
    except TimeoutError: return dict(name=row["name"], crossings=int(row.get("crossing_number") or 0), err="timeout 120 s")
    finally: signal.alarm(0)

if __name__ == "__main__":
    n, out = int(sys.argv[1]), sys.argv[2]
    done = set()
    if os.path.exists(out):
        for l in open(out):
            try: done.add(json.loads(l)["name"])
            except Exception: pass
    L = [r for r in link_list()[1:] if r.get("name") and r["name"][0].isdigit() and r["name"] != "0_1"
         and r.get("pd_notation") and r["name"] not in done]
    L.sort(key=lambda r: int(r.get("crossing_number") or 0))
    print("already done", len(done), "to test", len(L), flush=True)
    with open(out, "a") as f, Pool(n) as P:
        for i, r in enumerate(P.imap_unordered(capped, L, chunksize=4)):
            f.write(json.dumps(r) + "\n"); f.flush()
            if i % 500 == 0: print(i, flush=True)
