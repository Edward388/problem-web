"""Grid of H-RING-ONE' step 2 (fixed and committed before computing). Data only, shared by both codes."""
def points():
    pts = []
    k = 0
    for m in (2.5, 4.0, 8.0, 12.0):
        for dd in ((1, 1, 0.1), (1, 0.3, 3), (1, 5, 0.2), (0.5, 1, 2)):
            k += 1
            w = (1, 2, 0.5)
            pts.append(dict(fam='R', idx='R%d' % k, kinds=('hill', 'hill', 'hill'), m=m,
                            A=tuple(20.0 * dd[i] * w[i] for i in range(3)), d=tuple(float(x) for x in dd)))
    k = 0
    for p in (9.0, 12.0, 20.0):
        for c in (0.02, 0.2, 0.8, 2.0):
            k += 1
            s = c ** (1 / 3)
            pts.append(dict(fam='G', idx='G%d' % k, kinds=('hill', 'lin', 'lin'), m=p, A=(1.0, 1.0, 1.0),
                            d=(2 * s, s, 0.5 * s)))
    for c in (0.02, 0.2):
        k += 1
        s = c ** (1 / 3)
        pts.append(dict(fam='G', idx='G%d' % k, kinds=('hill', 'lin', 'lin'), m=12.0, A=(1.0, 1.0, 1.0), d=(s, s, s)))
    return pts
SIGN = {'R': (1, -1, 1), 'G': (1, 1, 1), 'C': (1, -1, 1)}
