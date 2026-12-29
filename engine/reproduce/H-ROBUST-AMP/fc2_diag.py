#!/usr/bin/env python3
"""FC-2: isolated chunk amplification ratios phi/rho(K_Nc) at the pure ends (Code F)."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import sys, fc2_scan as S, fc2_chunkf as CF
r=float(sys.argv[1])
for (h,n,cl,eps) in [(1,30,0,0.01),(1,120,0,0.01),(1,120,0,0.001),(1,60,0,0.001)]:
    Nc=h+2*n
    for lam in (0.0,1.0):
        phi=CF.chunk_float(h,n,cl,eps,r,lam)[0]; print('F',h,n,eps,'lam',lam,'ratio',phi/S.kn_float(Nc,r,lam), flush=True)
for (h,n,cl,eps) in [(10,25,1,0.01),(10,25,0,0.01),(10,25,1,0.001),(20,40,1,0.01),(5,40,1,0.01),(1,60,0,0.01)]:
    Nc=h+2*n
    for lam in (1.0,0.0):
        phi=CF.chunk_float(h,n,cl,eps,r,lam)[0]; print('B',h,n,cl,eps,'lam',lam,'ratio',phi/S.kn_float(Nc,r,lam), flush=True)
