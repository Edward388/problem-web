# judge_pairs.py OUTDIR [NMAX] -- three-way judge (decision rule fixed before the runs; see README.md). Reads OUTDIR/A_r<n>.out, OUTDIR/B_r<n>.out, n = 2..NMAX (80).
import sys, os, re
out = sys.argv[1]; NMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 80
def rd(path):
    fp = None; pairs = {}; done = False
    if not os.path.exists(path): return None
    for L in open(path):
        w = L.split()
        if not w: continue
        if w[0] == 'FP': fp = int(w[3])
        elif w[0] == 'PAIR': pairs[(int(w[1]), int(w[2]))] = w[3:]
        elif L.strip() == 'ALL DONE': done = True
    return {'fp': fp, 'pairs': pairs, 'done': done}
A = {n: rd(os.path.join(out, 'A_r%d.out' % n)) for n in range(2, NMAX + 1)}
B = {n: rd(os.path.join(out, 'B_r%d.out' % n)) for n in range(2, NMAX + 1)}
verdict = {}; notes = []
fpbad = set()
for n in range(2, NMAX + 1):
    a, b = A[n], B[n]
    if a and b and a['done'] and b['done'] and (a['fp'] is None or a['fp'] != b['fp']): fpbad.add(n); notes.append('FP mismatch row %d' % n)
for n in range(2, NMAX + 1):
    for j in range(1, n):
        a, b = A[n], B[n]
        if not (a and b and a['done'] and b['done']) or (j, n) not in a['pairs'] or (j, n) not in b['pairs']: verdict[(j, n)] = 'U'; continue
        if n in fpbad or j in fpbad: verdict[(j, n)] = 'U'; continue
        da = int(a['pairs'][(j, n)][1]); bc = b['pairs'][(j, n)][0] == 'B_COPRIME'
        if da == 0 and bc: verdict[(j, n)] = 'C'
        elif da >= 1 and not bc: verdict[(j, n)] = 'X'; notes.append('COMMON FACTOR (j, n) = (%d, %d), gcd degree %d' % (j, n, da))
        else: verdict[(j, n)] = 'U'; notes.append('A/B disagree (j, n) = (%d, %d): A deg %d, B %s' % (j, n, da, b['pairs'][(j, n)][0]))
def nchk():
    N = 1
    for n in range(2, NMAX + 1):
        if all(verdict[(j, n)] == 'C' for j in range(1, n)): N = n
        else: break
    return N
cnt = lambda lo, hi, v: sum(1 for (j, n), x in verdict.items() if lo <= n <= hi and x == v)
for lo, hi in [(2, 60), (61, NMAX)]:
    print('rows %d-%d: coprime %d / common factor %d / undecided %d (pairs planned %d)' % (lo, hi, cnt(lo, hi, 'C'), cnt(lo, hi, 'X'), cnt(lo, hi, 'U'), sum(n - 1 for n in range(lo, hi + 1))))
for s in notes[:200]: print(s)
und = [k for k, x in verdict.items() if x == 'U']
if und:
    rows = sorted(set(n for j, n in und)); print('undecided rows:', ' '.join(map(str, rows)))
N = nchk(); x60 = cnt(2, 60, 'X'); x80 = cnt(61, NMAX, 'X')
print('PRED P1 = %s' % ('YES' if N >= 60 else ('NO (common factor)' if x60 else 'UNDECIDED')))
print('PRED P2 = %s' % ('YES' if N >= NMAX else ('NO (common factor)' if x80 else 'UNDECIDED')))
print('PRED P3 = %s' % ('NO (%d rows)' % len(fpbad) if fpbad else 'YES'))
print('PRED N_checked = %d' % N)
print('UNDECIDED total = %d' % len(und))
