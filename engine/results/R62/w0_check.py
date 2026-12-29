"""Re-check WELL_R67 W0 (D_5) with this folder's independent code: zero weights as in WELL (signed graph),
and with every missing reflection given weight 1/1000 (so all 20 weights positive, as Q9.3 requires).
Writes cand_w0_eps.json / cand_w0_zero.json; exact check by exact12.py with CAND env var not used: run separately."""
import json, os
here = os.path.dirname(os.path.abspath(__file__))
a = {(3,4):3,(4,5):12,(3,5):25,(1,4):10,(1,2):13}
b = {(1,2):19,(3,5):3,(2,3):17,(4,5):23,(2,5):2}
names = [[s,i,j] for s in '+-' for i in range(1,6) for j in range(i+1,6)]
for tag, eps in (('zero','0'), ('eps','1/1000')):
    w = []
    for s,i,j in names:
        d = a if s == '+' else b
        w.append(str(d[(i,j)]) if (i,j) in d else eps)
    json.dump({"names": names, "w": w}, open(os.path.join(here, 'cand_w0_%s.json' % tag), 'w'), indent=1)
print("written")
