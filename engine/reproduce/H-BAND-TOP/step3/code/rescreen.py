# Re-screen the 20 best media of one screening file with code A at Rc=8 (coarse grid M=8); writes rescreen_<file>.
import sys, json, time; sys.path.insert(0, sys.argv[1]); import numpy as np, cont
src = sys.argv[2]; L = [json.loads(l) for l in open(src)]; L.sort(key=lambda r: -r['relD']); out = open(sys.argv[3], 'w'); t0 = time.time()
for r in L[:20]:
    Gd = cont.group(r['grp']); P, onb = cont.grid(Gd, 8); pw = cont.PW(Gd, r['med'], 8, 128); e = np.array([pw.eig(k)[0] for k in P])
    r2 = dict(r); r2['relD5'] = r['relD']; r2['relD'] = float((e[~onb].max() - e[onb].max())/(e.max() - e.min())); r2['kmax'] = P[int(e.argmax())].tolist()
    out.write(json.dumps(r2) + '\n')
print('done', round(time.time()-t0, 1))
