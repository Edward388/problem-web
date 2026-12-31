# LE-33 reproduce

Literature error LE-33: arXiv:2608.18251v1, Theorem 1 (ii)-(iii): false for arbitrary initial values (exact counterexample)

Run: `python3 le33_check.py` (Python 3 standard library only, under one second).

Instance: plant z' = theta, y = z (A = 0, beta = 0, Psi = 1, C = 1), one mode (or two identical modes), observer (15) of the paper, initial errors thetatilde(t_k) = 0, ztilde(t_k) = -1.

Part 1 is exact rational arithmetic: at 200 random rational states it checks the error identities used in the argument (eta' = -K eta, the cascade form of the thetatilde equation, and the full Lyapunov derivative with the cross term that the proof drops), and that the forcing of the thetatilde equation is positive when thetatilde = 0, eta < 0, Lambda > 0.
Part 2 checks the closed form for q = rho_z = S(t_k) = 1: S = 1, K = 1, Lambda = 1 - e^{-t}, eta = -e^{-t} (identities in u = e^{-t}), and the excitation condition (14) with T_min = 2.
Part 3 integrates the plant and the observer (15) themselves in 40-digit decimal arithmetic (RK4, step sizes 0.01 and 0.005) at rho_theta = 0.03, the value of the paper's example, with q = rho_z = S(t_k) = Gamma(t_k) = 1: thetatilde stays positive after t_k, while Theorem 1 (ii) requires it to be 0 at t_{k+1}. The numbers illustrate the exact sign argument; they are not needed for it.
Part 4 checks (iii) at t = t_k with eps_z as given in the proof (32) and the valid constants c0 = 1, lambda = 1.

Expected output:
```
PASS part 1: eta' = -K eta, cascade form of thetatilde', and V' = -rho V - N tt^2 - 2 tt Lambda q eta (cross term) hold exactly at 200 rational states
PASS part 1: with thetatilde = 0, eta < 0, Lambda > 0, Gamma > 0 the forcing -Gamma^{-1} Lambda q eta is > 0 (exact)
PASS part 2: S = 1 is the exact solution (S' = -S + 1 = 0), so K = 1
PASS part 2: Lambda = 1 - e^{-t} solves Lambda' = -Lambda + 1, Lambda(0) = 0 (identity in u = e^{-t})
PASS part 2: eta = -e^{-t} solves eta' = -eta, eta(t_k) = ztilde(t_k) = -1, and eta < 0 < Lambda for t > t_k (identity in u = e^{-t})
PASS part 2: excitation (14): int_0^2 N = int_0^2 (1-e^{-s})^2 ds = 0.7615127470 > 0, so T_min = 2 works
  AT = 2, rho_theta = 0.03: thetatilde(t_k+AT) = 0.214696729659 (h = 0.01), 0.214696729727 (h = 0.005); ||thetatilde||_Gamma = 0.279020006178; bound of (ii) = 0
PASS part 3, AT = 2: step sizes agree to 1e-9, thetatilde > 0 at every step after t_k, so (ii) fails
  AT = 5, rho_theta = 0.03: thetatilde(t_k+AT) = 0.106102354409 (h = 0.01), 0.106102354430 (h = 0.005); ||thetatilde||_Gamma = 0.216924104423; bound of (ii) = 0
PASS part 3, AT = 5: step sizes agree to 1e-9, thetatilde > 0 at every step after t_k, so (ii) fails
PASS part 4, AT = 2: eps_z of (32) = e^{-AT} = 0.135335 < 1 = ||ztilde(t_k)||, so (iii) fails at t = t_k
PASS part 4, AT = 5: eps_z of (32) = e^{-AT} = 0.006738 < 1 = ||ztilde(t_k)||, so (iii) fails at t = t_k
ALL PASS
```
