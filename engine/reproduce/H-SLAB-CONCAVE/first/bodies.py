"""Convex bodies in R^2 for the H-SLAB-CONCAVE first case (window 6, r88 SLAB2).
Each body: exact V, S; membership inside(x, y) (vectorised, closed set); boundary sampler bpts(h) (ordered, corners included);
exit(x, y, dx, dy, hmax): distance from an inside point to the boundary along a unit axis direction, by bisection on inside()."""
import numpy as np
def seg(p, q, h):
    p = np.asarray(p, float); q = np.asarray(q, float); n = max(1, int(np.ceil(np.linalg.norm(q-p)/h)))
    t = np.arange(n)/n; return p[None, :]+t[:, None]*(q-p)[None, :]
def arc(c, r, a0, a1, h):
    n = max(1, int(np.ceil(r*abs(a1-a0)/h))); t = a0+(a1-a0)*np.arange(n)/n
    return np.c_[c[0]+r*np.cos(t), c[1]+r*np.sin(t)]
def halfplanes(P):
    """inside test for a convex polygon P (counter-clockwise vertices)"""
    P = np.asarray(P, float); Q = np.roll(P, -1, 0)
    def f(x, y, tol=0.0):
        ok = np.ones(np.shape(x), bool)
        for (ax, ay), (bx, by) in zip(P, Q):
            ok &= (bx-ax)*(y-ay)-(by-ay)*(x-ax) >= -tol
        return ok
    return f
class Body:
    def __init__(self, name, V, S, inside, bfun):
        self.name, self.V, self.S, self.inside, self.bfun = name, V, S, inside, bfun; self.L = V/S
    def bpts(self, h): return self.bfun(h)
    def exit(self, x, y, dx, dy, hmax):
        lo = np.zeros_like(x); hi = np.full_like(x, hmax)
        for _ in range(60):
            m = 0.5*(lo+hi); ins = self.inside(x+m*dx, y+m*dy); lo = np.where(ins, m, lo); hi = np.where(ins, hi, m)
        return 0.5*(lo+hi)
def polygon(name, P):
    P = np.asarray(P, float); Q = np.roll(P, -1, 0)
    V = 0.5*np.sum(P[:, 0]*Q[:, 1]-Q[:, 0]*P[:, 1]); S = np.sum(np.linalg.norm(Q-P, axis=1))
    return Body(name, V, S, halfplanes(P), lambda h: np.vstack([seg(a, b, h) for a, b in zip(P, Q)]))
def triangle(): return polygon('triangle', [(0, 0), (1, 0), (0.5, np.sqrt(3)/2)])
def square(): return polygon('square', [(0, 0), (1, 0), (1, 1), (0, 1)])
def disc():
    return Body('disc', np.pi, 2*np.pi, lambda x, y: x*x+y*y <= 1.0, lambda h: arc((0, 0), 1.0, 0, 2*np.pi, h))
def sector(deg):
    a = np.deg2rad(deg); hp = halfplanes([(0, 0), (1, 0), (np.cos(a), np.sin(a))]) if deg < 180 else None
    ins = lambda x, y: (x*x+y*y <= 1.0) & (y >= 0) & (np.sin(a)*x-np.cos(a)*y >= 0)
    bf = lambda h: np.vstack([seg((0, 0), (1, 0), h), arc((0, 0), 1.0, 0, a, h), seg((np.cos(a), np.sin(a)), (0, 0), h)])
    return Body('sector%d' % deg, a/2, 2+a, ins, bf)
def hybrid(d):
    g = np.arccos(1.0/d); T1 = (np.cos(g), np.sin(g)); T2 = (np.cos(g), -np.sin(g)); tip = (d, 0.0)
    kite = halfplanes([(0, 0), T2, tip, T1])
    ins = lambda x, y: (x*x+y*y <= 1.0) | kite(x, y)
    bf = lambda h: np.vstack([seg(T2, tip, h), seg(tip, T1, h), arc((0, 0), 1.0, g, 2*np.pi-g, h)])
    s = np.sqrt(d*d-1)
    return Body('hybrid%d' % d, np.pi-g+s, 2*s+2*np.pi-2*g, ins, bf)
def all_bodies():
    return [triangle(), sector(60), sector(90), sector(120), disc(), square(), hybrid(3), hybrid(6), hybrid(12)]
