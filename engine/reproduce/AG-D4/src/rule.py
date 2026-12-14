"""rule.py: the AG-D4 rule (R1) and a reader for klzg.c output.

  python3 rule.py predict a b c            R1 verdict for the triangle W(a,b,c) (inf allowed)
  python3 rule.py report a b c < klzg.out  summary of one klzg.c run: identity check, intervals tested,
                                           minimal failure (u, v, Z, first index i with z_i^2 < z_{i-1} z_{i+1}),
                                           and whether the observed verdict agrees with R1 up to the run's length bound.
R1 (rank 3, irreducible): Z_{u,v} is log-concave on every Bruhat interval iff every finite label is <= 6,
a label 6 occurs only when no label is 2, and W is not H3 = W(2,3,5).
Predicted first-failure length l(v) (used only as a guide): bad label m with a 2: m+4 (m >= 6);
without a 2: 15 for m = 7, m+5 for 8 <= m <= 12, m+4 for m >= 13 (corrected after the attack, see README); H3: 13.
"""
import sys, re
INF = 10**6
def lab(x): return INF if x in ('inf', '0', 'i') else int(x)
def r1_lc(t):
    t = sorted(t)
    if t.count(2) >= 2: return True            # reducible: A1 x I2(m) is log-concave (product of LC sequences)
    if t == [2, 3, 5]: return False
    if any(m != INF and m > 6 for m in t): return False
    if 6 in t and 2 in t: return False
    return True
def first_len(t):
    t = sorted(t); has2 = (t[0] == 2)
    if t.count(2) >= 2: return None
    if t == [2, 3, 5]: return 13
    L = []
    for m in t:
        if m in (2, INF): continue
        if has2 and m >= 6: L.append(m + 4)
        elif not has2 and m == 7: L.append(15)
        elif not has2 and 8 <= m <= 12: L.append(m + 5)
        elif not has2 and m >= 13: L.append(m + 4)
    return min(L) if L else None
def first_bad(z):
    for i in range(1, len(z) - 1):
        if z[i] * z[i] < z[i - 1] * z[i + 1]: return i
    return None
if __name__ == '__main__':
    t = [lab(x) for x in sys.argv[2:5]]
    name = '(' + ','.join('inf' if x == INF else str(x) for x in t) + ')'
    pred = r1_lc(t); fl = first_len(t)
    if sys.argv[1] == 'predict':
        print(name, 'R1:', 'log-concave' if pred else f'not log-concave (first failure expected at l(v) = {fl})'); sys.exit()
    txt = sys.stdin.read()
    bound = int(re.search(r'BOUND (\d+) elements (\d+)', txt).group(1)); nel = int(re.search(r'BOUND (\d+) elements (\d+)', txt).group(2))
    idc = re.search(r'KL/R identity check: (\d+) bad of (\d+)', txt)
    nt = re.search(r'intervals tested (\d+)', txt).group(1)
    nf = re.search(r'Z\(IC open\)\s+failures (\d+)', txt).group(1)
    mf = re.search(r'MINFAIL l\(v\)=(\d+) L=(\d+) u=(\S+) v=(\S+) Z ([\d ]+)', txt)
    print(f'{name}: length bound {bound}, elements built {nel}, intervals tested {nt}, Z failures {nf}')
    print(f'  KL/R identity check: {idc.group(1)} bad of {idc.group(2)}' + ('  (OK)' if idc.group(1) == '0' else '  (FAILED: discard this run)'))
    if mf:
        z = [int(x) for x in mf.group(5).split()]; i = first_bad(z)
        print(f'  minimal failure: l(v) = {mf.group(1)}, l(u,v) = {mf.group(2)}')
        print(f'    u = {mf.group(3)}')
        print(f'    v = {mf.group(4)}')
        print(f'    Z = {",".join(map(str, z))}')
        print(f'    first non-log-concave index i = {i}: {z[i]}^2 = {z[i]**2} < {z[i-1]}*{z[i+1]} = {z[i-1]*z[i+1]}')
    else:
        print(f'  no failure up to l(v) <= {bound}')
    obs = mf is None
    if pred:
        verdict = 'agrees with R1 (predicted log-concave; checked only up to the bound)' if obs else 'DISAGREES with R1'
    else:
        if obs: verdict = f'no failure yet: bound {bound} is below the predicted first failure length {fl}' if fl and bound < fl else 'DISAGREES with R1'
        else: verdict = 'agrees with R1 (predicted failure found' + (f', at the predicted length {fl})' if int(mf.group(1)) == fl else f'; predicted first length {fl})')
    print('  ' + verdict)
