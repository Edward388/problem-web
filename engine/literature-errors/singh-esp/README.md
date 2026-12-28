# Spectral radius below 1/L said to give the echo state property (Singh et al. 2025)

**Source.** P. Singh, A. Kumar, S. Ghosh, Hrishit B P and B. Raman, "Dynamics and Computational Principles of Echo State Networks:
A Mathematical Perspective", arXiv:2504.11757v1 (16 Apr 2025), Sec. 2, Theorem 2.1 and its proof. Read in the arXiv PDF (v1, the only version).

**Printed.** For the reservoir x(t+1) = F(W x(t) + W_in u(t+1) + b), with F componentwise and Lipschitz with constant L in a norm,
Theorem 2.1 says that if the spectral radius ρ(W) is below 1/L, the system has the echo state property: for every bounded input
there is a unique trajectory, and two trajectories with the same input and different initial states converge together.
The proof bounds the distance by L ‖W‖ and then chooses a norm with ‖W‖ ≤ r < 1/L.

**Found.** The theorem is false as stated.
- Take F = tanh (L = 1 in the Euclidean norm, and in every l^p norm), zero input, b = 0 and W = [[0, 10], [−0.012, 1.1]],
  the two-dimensional example of Yildiz, Jaeger and Kiebel (2012, Fig. 6).
- ρ(W) = (1.1 + √0.73)/2 = 0.9772 < 1, but x ↦ tanh(Wx) has fixed points other than the origin, so the constant solutions 0 and x*
  have the same input and never come together.
- The proof changes the norm without changing L: in the adapted norm the Lipschitz constant of F is in general larger.
- The statement holds with the operator norm induced by the same norm (for example the largest singular value) in place of ρ;
  here the largest singular value is 10.06. No other statement in the paper restricts the theorem.

**Method.** [`literr_singh_certify.py`](literr_singh_certify.py) derives the eigenvalues in closed form and reduces the fixed points to the zeros of
g(s) = atanh(s) + 0.012 tanh(10 s) − 1.1 s; correctly rounded 60-digit arithmetic gives g(0.05) > 0, g(0.3) < 0 and g(0.9) > 0 with margins far above
the rounding error, so g has zeros in (0.05, 0.3) and (0.3, 0.9) (and, by oddness, two more). [`literr_singh_iterate.py`](literr_singh_iterate.py) is a
separate floating-point check: from (1, 1) the orbit converges to the attracting fixed point (0.9997, 0.4384) while the origin is also a fixed point;
for the four-dimensional example of the same paper (Eq. 6, ρ = 0.9547) five random orbits stay at norm at least 1.268.

**Run.** `python3 literr_singh_certify.py` and `python3 literr_singh_iterate.py` (standard library only, a few seconds). Output: [`output.txt`](output.txt).

**Independent source.** I. B. Yildiz, H. Jaeger and S. J. Kiebel, "Re-visiting the echo state property", Neural Networks 35 (2012) 1–9
([journal](https://doi.org/10.1016/j.neunet.2012.07.005), [preprint](https://www.ai.rug.nl/minds/uploads/2519_Yildizetal12.pdf)), Sec. 3, gives these examples
and states that ρ(W) < 1 is not sufficient for the echo state property, in the same model with tanh and zero input.

**Not known to us.** Whether the sources the theorem is attributed to (Jaeger 2001, Lukoševičius 2012) state it in this form; we did not open them.

Found by the conjecture engine while checking the literature behind its question on when large random reservoirs forget their initial state.
We have not contacted the authors.
