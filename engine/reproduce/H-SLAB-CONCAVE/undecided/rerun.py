"""Rerun of one UNDECIDED point of the H-SLAB-CONCAVE first case (run on a computing cluster).
Cause of the 3 fine-level failures (first/run_cell.py): the fine mesh h = L/(k max(1, min(Phi, 2.5))) changes with Phi, so at
Phi = 1.5 (2.5) a NEW fine solver started Newton from u = 1 (no continuation). Here: on the SAME mesh as the first run (same h,
same codes first/femA.py, first/fdB.py, same damped Newton, same tolerances), continuation in Phi from 0 to the target with an
adaptive step (halved on a failed solve, a failed solve leaves the state unchanged; grown x1.5 on success). For u^0.2: the
Phi path uses f_delta with delta = 1e-3, then at the target delta -> 1e-9 along log10(delta) with waypoints 1e-5, 1e-7, 1e-9
(adaptive step); e_delta = |eta(1e-9) - eta(1e-7)| added to e as in the first run. Levels k = 10, 20 as in the first run.
Checkpoint: state saved to $A6_UNIT_CKPT (npz) at most every 300 s and after each level; resumed if present.
Prints ONE JSON line (same keys as first/out/points.jsonl + method fields). Usage: python3 rerun.py LAW BODY CODE PHI [--smoke]"""
import sys, os, json, time, numpy as np
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(here, '..', 'first'))
import laws, bodies, femA, fdB
law, bname, code, Phi = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]); smoke = '--smoke' in sys.argv
KS = (4, 8) if smoke else (10, 20)
slab = json.load(open(os.path.join(here, '..', 'first', 'out', 'slab_%s.json' % law)))[repr(Phi)]
b = {x.name: x for x in bodies.all_bodies()}[bname]; Sol = femA.Solver if code == 'A' else fdB.Solver
phiT = Phi/b.L; f, fp = laws.get(law); dead = (law == 'u^0.2')
ck = os.environ.get('A6_UNIT_CKPT', ''); st = dict(done={}, k=None)
if ck and os.path.exists(ck + '.npz'):
    z = np.load(ck + '.npz', allow_pickle=True); st = z['st'].item(); print('resumed', st['k'], st.get('phase'), st.get('cur'), file=sys.stderr)
last = [time.time()]
def save(u, force=False):
    if not ck or (not force and time.time()-last[0] < 300): return
    s = dict(st); s['u'] = None if u is None else u.copy(); np.savez(ck + '.tmp.npz', st=np.array(s, dtype=object))
    os.replace(ck + '.tmp.npz', ck + '.npz'); last[0] = time.time()
stats = {}
for k in KS:
    if repr(k) in st['done']: continue
    t0 = time.time(); h = b.L/(k*max(1.0, min(Phi, 2.5))); sol = Sol(b, h)
    if st['k'] == k and st.get('u') is not None: sol.u = st['u']
    else: st.update(k=k, phase='phi', cur=0.0, step=phiT/10, nfail=0, nstep=0, e7=None, u=None)
    fq, fpq = (laws.power(0.2, 1e-3) if dead else (f, fp))
    eta = None; ok = True
    while st['phase'] == 'phi':
        if st['cur'] >= phiT: st['phase'] = 'delta' if dead else 'end'; break
        nxt = min(phiT, st['cur']+st['step']); r = sol.solve(fq, fpq, nxt)
        if r is None:
            st['nfail'] += 1; st['step'] /= 2
            if st['step'] < phiT*1e-6: ok = False; break
            continue
        st['cur'] = nxt; st['nstep'] += 1; st['step'] = min(st['step']*1.5, phiT/4); eta = r; st['u'] = sol.u; save(sol.u)
    if ok and st['phase'] == 'phi': st['phase'] = 'delta' if dead else 'end'
    if ok and dead and st['phase'] == 'delta':
        if st.get('dcur') is None: st.update(dcur=-3.0, dstep=1.0)
        if sol.u is None or st['dcur'] == -3.0:
            eta = sol.solve(*laws.power(0.2, 1e-3), phiT)
            if eta is None: ok = False
        while ok and st['dcur'] > -9.0 + 1e-12:
            way = [w for w in (-5.0, -7.0, -9.0) if w < st['dcur'] - 1e-12][0]
            nxt = max(way, st['dcur']-st['dstep']); r = sol.solve(*laws.power(0.2, 10.0**nxt), phiT)
            if r is None:
                st['nfail'] += 1; st['dstep'] /= 2
                if st['dstep'] < 1e-4: ok = False
                continue
            st['dcur'] = nxt; st['nstep'] += 1; st['dstep'] = min(st['dstep']*1.5, 2.0); eta = r; st['u'] = sol.u
            if abs(nxt+7.0) < 1e-12: st['e7'] = r
            save(sol.u)
    if ok and eta is None: eta = sol.solve(fq, fpq, phiT)
    if not ok: eta = None
    st['done'][repr(k)] = dict(eta=eta, e7=st.get('e7'), nstep=st['nstep'], nfail=st['nfail'], sec=round(time.time()-t0, 1))
    st.update(k=None, u=None, dcur=None); save(None, force=True)
    print('level', k, st['done'][repr(k)], file=sys.stderr, flush=True)
c, fi = st['done'][repr(KS[0])], st['done'][repr(KS[1])]
rec = dict(law=law, body=bname, code=code, Phi=Phi, eta_slab=slab, eta_c=c['eta'], eta_f=fi['eta'], sec=c['sec']+fi['sec'],
           method='rerun: Phi-continuation (adaptive step) on the first-run meshes, same damped Newton', levels=list(KS),
           steps=[c['nstep'], fi['nstep']], failed_steps=[c['nfail'], fi['nfail']], smoke=smoke)
if c['eta'] is not None and fi['eta'] is not None:
    rec['D'] = (fi['eta']-slab)/slab; rec['e'] = abs(fi['eta']-c['eta'])/slab
    if dead:
        if fi['e7'] is None: rec.pop('D'); rec.pop('e')
        else: rec['e_delta'] = abs(fi['eta']-fi['e7'])/slab; rec['e'] += rec['e_delta']
print(json.dumps(rec), flush=True)
