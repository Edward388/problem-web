#!/usr/bin/env python3
"""Driver: AKLT gap scan over all connected graphs of max degree <= D on n vertices (geng), restartable.

usage: run_aklt.py GENG D n outdir nprocs [chunk] [extra geng flags, comma-separated, or -] [res/mod]
Writes outdir/D{D}_n{n}/chunk_XXXXX.g6 (graph6 input), chunk_XXXXX.jsonl (one JSON line per graph, appended as it goes)
and chunk_XXXXX.done when the chunk is complete.  A restart skips .done chunks and the graphs already written.
Graphs are ordered by number of edges descending inside the list so that heavy ones start first.
"""
import sys, os, subprocess, json, glob
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import aklt


def work(path):
    out = path[:-3] + ".jsonl"; done = path[:-3] + ".done"
    if os.path.exists(done):
        return path, 0
    lines = [l.strip() for l in open(path) if l.strip()]
    have = 0
    if os.path.exists(out):
        good = []
        for l in open(out):
            try:
                json.loads(l); good.append(l)
            except Exception:
                break
        have = len(good)
        with open(out, "w") as f:
            f.writelines(good)
    with open(out, "a") as f:
        for g in lines[have:]:
            n, edges = aklt.g6_decode(g)
            try:
                r = aklt.analyse(n, edges, k=6, dense_max=2500)
            except Exception as e:
                r = {"error": repr(e)}
            r["g6"] = g
            f.write(json.dumps(r) + "\n"); f.flush()
    open(done, "w").close()
    return path, len(lines) - have


def main():
    geng, D, n, outdir, nprocs = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], int(sys.argv[5])
    chunk = int(sys.argv[6]) if len(sys.argv) > 6 else 100
    extra = sys.argv[7].split(",") if len(sys.argv) > 7 and sys.argv[7] != "-" else []
    resmod = sys.argv[8] if len(sys.argv) > 8 else None
    tag = "".join(x.replace("-", "") for x in extra)
    d = os.path.join(outdir, f"D{D}_n{n}" + (f"_{tag}" if tag else "") + (f"_r{resmod.replace('/', 'm')}" if resmod else ""))
    os.makedirs(d, exist_ok=True)
    if not glob.glob(os.path.join(d, "chunk_*.g6")):
        cmd = [geng, "-cq", f"-D{D}"] + extra + [str(n)] + ([resmod] if resmod else [])
        gs = subprocess.run(cmd, capture_output=True, text=True, check=True).stdout.split()
        # heavy first: sort by Hilbert size proxy = sum log(deg+1)
        def w(g):
            nn, e = aklt.g6_decode(g)
            deg = [0] * nn
            for u, v in e: deg[u] += 1; deg[v] += 1
            import math
            return -sum(math.log(x + 1) for x in deg)
        gs.sort(key=w)
        with open(os.path.join(d, "COUNT"), "w") as f:
            f.write(f"{len(gs)}\n")
        for i in range(0, len(gs), chunk):
            with open(os.path.join(d, f"chunk_{i // chunk:05d}.g6"), "w") as f:
                f.write("\n".join(gs[i:i + chunk]) + "\n")
    paths = sorted(glob.glob(os.path.join(d, "chunk_*.g6")))
    todo = [p for p in paths if not os.path.exists(p[:-3] + ".done")]
    print(f"{d}: {len(paths)} chunks, {len(todo)} to do", flush=True)
    with Pool(nprocs) as pool:
        for p, k in pool.imap_unordered(work, todo):
            print("done", os.path.basename(p), k, flush=True)
    open(os.path.join(d, "ALL.done"), "w").close()


if __name__ == "__main__":
    main()
