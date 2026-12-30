# LE-13 reproduce

Checks for the literature error LE-13 (gradient-dominance proof in a NeurIPS 2025 paper on PID policy gradients).

- `pid.py`: the discrete-time PID-augmented LQR cost J, its gain gradient grad_K J = 2 E_K Sigma_K (checked against central finite differences), and the PID-parameter gradient.
- `stat.py`: finds the interior stationary point for G(s) = (20 s^2 + s + 1)/(s+1)^3 (zero-order hold, tau = 0.05, Y = R = 1, x_0 ~ N(0, I)) and prints ||grad_K~ J|| (about 0) and ||grad_K J|| (about 132.97).
- `grid.py`: small search for stationary points that are not globally optimal (none found).

Run with Python 3 and numpy/scipy from this folder, e.g. `python3 stat.py . 0.05 20,1,1 0.84,0.006,0.025` (arguments: folder containing pid.py, tau, numerator coefficients of G, starting PID gains).
