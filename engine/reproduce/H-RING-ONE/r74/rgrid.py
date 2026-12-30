"""Grid of H-RING-ONE well round 74 (data only, shared by all codes). Fixed in PREDICTION_R74.md before computing.
A ring: x_i' = A_i f_i(x_{i-1}) - d_i x_i, i = 0..N-1 (x_{-1} = x_{N-1}).
Link kinds: ('hill', m): 1/(1+u^m); ('lin',): u; ('dh', n, K): 0.5/(1+u^n) + 0.5/(1+(u/K)^n) (control only, not in the head's class).
Gain: A_i = a d_i w_i on nonlinear links, A_i = d_i w_i on linear links; a = kappa * a_H (a_H = first Hopf gain, computed by
rl1.py and written to out/aH.json before any orbit search)."""
D1 = (1.0, 0.3, 3.0, 0.5, 2.0, 1.5, 0.2, 4.0, 0.7)
D2 = (0.5, 2.0, 1.0, 5.0, 0.25, 1.0, 3.0, 0.4, 1.5)
M1 = (3.0, 2.0, 4.0, 2.5, 6.0, 2.0, 3.5, 2.2, 5.0)
M2 = (8.0, 2.5, 5.0, 3.0, 2.0, 10.0, 2.5, 4.0, 3.0)
WT = (1.0, 2.0, 0.5, 1.5, 0.8, 1.2, 0.6, 1.8, 1.0)
KAPPAS = (1.1, 3.0, 20.0)

def configs():
    cs = []
    for tag, D, M, mg in (('1', D1, M1, 16.0), ('2', D2, M2, 24.0)):
        for N in (5, 7, 9):
            cs.append(dict(name='rep%d_%s' % (N, tag), N=N, links=[('hill', M[i]) for i in range(N)], d=D[:N], w=WT[:N]))
        for N in (4, 5, 6, 7, 9):
            cs.append(dict(name='gw%d_%s' % (N, tag), N=N, links=[('hill', mg)] + [('lin',)] * (N - 1), d=D[:N], w=WT[:N]))
        cs.append(dict(name='mix4_%s' % tag, N=4, links=[('hill', M[0]), ('hill', M[1]), ('hill', M[2]), ('lin',)],
                       d=D[:4], w=WT[:4]))
        cs.append(dict(name='mix6a_%s' % tag, N=6, links=[('hill', M[0]), ('lin',), ('hill', M[2]), ('lin',), ('hill', M[4]),
                       ('lin',)], d=D[:6], w=WT[:6]))
        cs.append(dict(name='mix6b_%s' % tag, N=6, links=[('hill', M[i]) for i in range(5)] + [('lin',)], d=D[:6], w=WT[:6]))
    return cs

def old_R(m, dd):
    """Round-72 N = 3 repressilator points (R6 = m 4, d (1, 0.3, 3); R8 = m 4, d (0.5, 1, 2)); same gain scheme."""
    return dict(name='R3', N=3, links=[('hill', m)] * 3, d=tuple(dd), w=(1.0, 2.0, 0.5))

R6 = dict(old_R(4.0, (1.0, 0.3, 3.0)), name='R6')
R8 = dict(old_R(4.0, (0.5, 1.0, 2.0)), name='R8')

def control(n, K):
    return dict(name='ctrl_n%g_K%g' % (n, K), N=3, links=[('dh', n, K)] * 3, d=(1.0, 1.0, 1.0), w=(1.0, 1.0, 1.0))
CONTROL_NK = [(n, K) for n in (4.0, 8.0) for K in (4.0, 6.0, 8.0, 10.0, 15.0, 20.0, 30.0, 50.0)]
# Amendment 1 (PREDICTION_R74.md Sec. 5): weighted double Hill, link ('dh', n, K, theta): theta/(1+u^n) + (1-theta)/(1+(u/K)^n)
def control2(n, K, th=0.8):
    return dict(name='ctrl2_n%g_K%g' % (n, K), N=3, links=[('dh', n, K, th)] * 3, d=(1.0, 1.0, 1.0), w=(1.0, 1.0, 1.0))
CONTROL2_NK = [(8.0, K) for K in (2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0, 8.0)] + [(12.0, K) for K in (2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0, 8.0)]

def gains(cfg, a):
    return tuple((a if cfg['links'][i][0] != 'lin' else 1.0) * cfg['d'][i] * cfg['w'][i] for i in range(cfg['N']))

def signs(cfg):
    """Sign adjustment sigma with z_i = sigma_i (x_i - x_i*): sigma_0 = 1, sigma_i = sigma_{i-1} * sign f_i'."""
    s = [1]
    for i in range(1, cfg['N']):
        s.append(s[-1] * (1 if cfg['links'][i][0] == 'lin' else -1))
    return s

def by_name(name):
    for c in configs():
        if c['name'] == name: return c
    if name.startswith('ctrl2_n'):
        n, K = name[7:].split('_K'); return control2(float(n), float(K))
    if name.startswith('ctrl_n'):
        n, K = name[6:].split('_K'); return control(float(n), float(K))
    return {'R6': R6, 'R8': R8}[name]
