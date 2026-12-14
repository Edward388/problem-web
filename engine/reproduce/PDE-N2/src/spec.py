"""Linearised spectrum of a smooth (k = 1) gCLM self-similar profile in dynamic-rescaling variables:
   Om_tau = -cw Om + (cl - a V) Om_xi + (H Om) Om - sponge Om,
   cw - cl = (1 - a) U1   (slope at 0 fixed),  cw = (a int V_xi Om + int (H Om) Om) / int Om  (int Om fixed).
At the profile cw = 1, cl = -beta.  Linearisation L phi computed as an exact matrix; eigenvalues by numpy.eig.
Symmetry modes (time translation, scaling) are removed by the two normalisations."""
import numpy as np, json
from common import *

def lin_matrix(g, W, a, beta, sponge):
    Hm, Vm, Dm, u1row = g.mats()
    N = g.N
    HW = g.Hil(W); V = g.V(W, HW); DW = g.D(W); DV = g.D(V)
    I = W.sum()
    # d(cw)[phi] = (a sum(D(V[phi]) W + DV phi) + sum(H phi W + HW phi) - cw * sum phi) / I, cw = 1
    DVm = Dm @ Vm
    dcw = (a * (W @ DVm + DV) + (W @ Hm + HW) - np.ones(N)) / I
    dcl = dcw - (1 - a) * u1row
    L = (-np.eye(N) + (-beta - a * V)[:, None] * Dm - a * DW[:, None] * Vm + DW[:, None] * dcl[None, :]
         - W[:, None] * dcw[None, :] + W[:, None] * Hm + np.diag(HW) - np.diag(sponge))
    return L

def spectrum(g, W, a, beta, sp_amp=2.0, sp_w=10.0, nshow=12):
    x = g.xi; Lr = x[-1]
    sponge = sp_amp * np.clip((x - (Lr - sp_w)) / sp_w, 0, 1) ** 2
    L = lin_matrix(g, W, a, beta, sponge)
    ev, V = np.linalg.eig(L)
    o = np.argsort(-ev.real)
    out = []
    for j in o[:nshow]:
        v = V[:, j]; av = np.abs(v); av /= av.max()
        # localisation: mass in the left 10% and the sponge region
        nL = len(v) // 10
        out.append(dict(re=float(ev[j].real), im=float(ev[j].imag), left=float(av[:nL].max()),
                        right=float(av[x > Lr - sp_w].max()), xipk=float(x[np.argmax(av)])))
    return out
