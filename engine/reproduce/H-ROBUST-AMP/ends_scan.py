#!/usr/bin/env python3
"""H-TWO-ENDS check (r70, 2026-12-29): exact signs of D(0) and D(1), D(lam) = rho^lam_r(G) - rho^lam_r(K_N), K_N without self-loops,
uniform initialisation. Part 1 (Code B, graph_full): all connected simple graphs N = 3..6, r in {w, 1001/1000, 101/100, 11/10}
(w = weak selection, D'(1) by dual numbers). Part 2 (Code C, dbta_weakpair): all connected simple graphs N = 7 from
out/fc0_graphs7.pkl, weak selection only. Resumable; BUDGET seconds per call. Run: work/tools/mac30.sh python3 ends_scan.py 1|2"""
import sys, os, time, json, pickle
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from fractions import Fraction as Fr
import graph_full as B
from lumped_kab import rho_kn, Dual
part = sys.argv[1]
OUT = os.path.join(HERE, "out", "ENDS_part%s.jsonl" % part)
done = set()
if os.path.exists(OUT):
    for l in open(OUT): o = json.loads(l); done.add((o["N"], o["edges"], o["r"], o["lam"]))
T0 = time.time(); BUD = float(os.environ.get("BUDGET", "25"))
def sgn(x): return (x > 0) - (x < 0)
with open(OUT, "a") as f:
    if part == "1":
        L = B.all_graphs(6)
        for N in range(3, 7):
            for g in L[N]:
                if not B.connected(N, g): continue
                es = str(list(g)); W = B.simple_graph(N, g)
                for rr in ["w", "1001/1000", "101/100", "11/10"]:
                    for lam in (Fr(0), Fr(1)):
                        if (N, es, rr, str(lam)) in done: continue
                        if time.time() - T0 > BUD: print("BUDGET STOP"); sys.exit(0)
                        if rr == "w":
                            v = B.fixation_uniform(W, Dual(1, 1), lam); k = rho_kn(N, Dual(1, 1), lam)
                            assert v.v == Fr(1, N); D = v.d - k.d
                        else:
                            r = Fr(rr); D = B.fixation_uniform(W, r, lam) - rho_kn(N, r, lam)
                        f.write(json.dumps({"N": N, "edges": es, "m": len(g), "r": rr, "lam": str(lam), "sign": sgn(D), "D": str(D), "Df": float(D)}) + "\n"); f.flush()
    else:
        import dbta_weakpair as C
        gs = pickle.load(open(os.path.join(HERE, "out", "fc0_graphs7.pkl"), "rb"))
        if isinstance(gs, dict): gs = gs.get(7, gs)
        kref = {lam: rho_kn(7, Dual(1, 1), lam).d for lam in (Fr(0), Fr(1))}
        for g in gs:
            if g[0] != 7: continue
            e = [tuple(x) for x in g[1]]
            if not B.connected(7, e): continue
            es = str(e); W = B.simple_graph(7, e)
            for lam in (Fr(0), Fr(1)):
                if (7, es, "w", str(lam)) in done: continue
                if time.time() - T0 > BUD: print("BUDGET STOP"); sys.exit(0)
                D = C.rho_prime(W, lam) - kref[lam]
                f.write(json.dumps({"N": 7, "edges": es, "m": len(e), "r": "w", "lam": str(lam), "sign": sgn(D), "D": str(D), "Df": float(D)}) + "\n"); f.flush()
print("UNIT COMPLETE ENDS part", part)
