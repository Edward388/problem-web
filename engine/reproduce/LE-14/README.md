# LE-14 reproduce

Secrecy gain of Construction A4 lattices (1/2)(C + 4Z^10) for two length-10 formally self-dual Z4 codes, with the definitions of
arXiv:2303.08083v3 (Definition 27, Theorem 28).

- `python3 le14_reproduce.py` (mpmath): builds the Lee-distance-6 double circulant code (first row 0,1,1,1,2) and the Lee-distance-4 code
  (first row 0,0,1,2,2; its weight enumerator equals Table II's [37, p. 229] row), checks formal self-duality, and prints the secrecy function at
  tau = 1 by two methods (weight enumerator through Jacobi theta functions; direct theta summation): 1.3787068570... and 1.4775922500....
- `python3 dc10.py pure` and `python3 dc10.py bdc <alpha> <beta>` (numpy, mpmath): enumerate pure (1024) and bordered (16384, in 16 pieces)
  double circulant codes of length 10, keep the formally self-dual ones, and print Lee distance and secrecy gain at the symmetry point per
  weight enumerator.
