#!/usr/bin/env python3
"""star_ladder.py -- Code D (independent of lumped_kab's elimination): exact fixation probability of the lambda-mixed Bd/dB
process on the star K_{1,b} by the ladder (2x2 transfer) recursion. States (c, j): centre type c in {0,1}, j mutant leaves.
Rail c = 0 only moves left ((0,j)->(0,j-1)) or up to (1,j); rail c = 1 only moves right ((1,j)->(1,j+1)) or down to (0,j).
Shooting: phi1(0) = 1, phi0(0) = 0, propagate, rescale by phi1(b). rho = (phi1(0) + b phi0(1)) / N (uniform start).
Usage: star_ladder.py check  -> compares with lumped_kab.rho_kab for b <= 12, several r, lambda (exact)."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr

def rates(b, r, lam):
    N = b + 1; one = 1 - lam
    def F(c, j): return r * (c + j) + (N - c - j)
    up0, dn0, up1, dn1 = {}, {}, {}, {}
    for j in range(1, b + 1):          # centre resident, j mutant leaves
        up0[j] = lam * (r * j) / F(0, j) + one * Fr(1, N) * (r * j) / (r * j + (b - j))
        dn0[j] = lam * Fr(1) / F(0, j) * Fr(j, b) + one * Fr(j, N)
    for j in range(0, b):              # centre mutant, j mutant leaves
        up1[j] = lam * r / F(1, j) * Fr(b - j, b) + one * Fr(b - j, N)
        dn1[j] = lam * Fr(b - j) / F(1, j) + one * Fr(1, N) * Fr(b - j) / (r * j + (b - j))
    return up0, dn0, up1, dn1

def rho_star(b, r, lam):
    N = b + 1; up0, dn0, up1, dn1 = rates(b, r, lam)
    p0 = [Fr(0)] * (b + 1); p1 = [Fr(0)] * (b + 1); p0[0] = 0; p1[0] = 1
    for j in range(0, b):
        beta = up1[j] / (up1[j] + dn1[j])
        p1[j + 1] = (p1[j] - (1 - beta) * p0[j]) / beta
        al = up0[j + 1] / (up0[j + 1] + dn0[j + 1])
        p0[j + 1] = al * p1[j + 1] + (1 - al) * p0[j]
    s = p1[b]
    return (p1[0] / s + b * p0[1] / s) / N

if __name__ == "__main__" and sys.argv[1:] == ["check"]:
    from lumped_kab import rho_kab
    bad = n = 0
    for b in range(2, 13):
        for r in (Fr(1001, 1000), Fr(11, 10), Fr(3, 2), Fr(5)):
            for lam in (Fr(0), Fr(1, 3), Fr(1, 2), Fr(4, 5), Fr(1)):
                n += 1; bad += rho_star(b, r, lam) != rho_kab(1, b, r, lam)
    print("STAR_LADDER vs lumped_kab: %d cases, %d mismatches" % (n, bad))
