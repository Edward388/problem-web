# Targeted scan of the "folding" mechanism: Schrodinger medium with diagonal channels (net (1,1)) whose extra half-translation
# symmetry (1/2,1/2) is broken only by wells at the Z^2 lattice points (depth Dw, radius r). Writes a set file for verify.py.
import sys, json; import numpy as np
base = json.loads(open(sys.argv[1]).read().splitlines()[2])   # nm3_all line 2 (p4 S, net 11, V0 400, w 0.027)
out = open(sys.argv[2], 'w')
for V0 in (400.0, 150.0):
    for r in (0.03, 0.06, 0.1):
        for Dw in (0.05, 0.3, 1.0, 3.0, 10.0, 30.0):
            m = dict(base['med']); m['V0'] = V0; m['Dw'] = Dw; m['r'] = r; m['segs'] = [[s[0], 1.0] for s in m['segs']]   # symmetric (one strength per orbit)
            out.write(json.dumps(dict(grp='p4', fam='S', fold=True, med=m)) + '\n')
