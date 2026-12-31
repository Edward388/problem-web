# LE-21 reproduce

Check for the literature error LE-21 (proof only): Lemma 3.7 of arXiv:2607.01665v1 (Zhou, Wang, Yao, Song, Wan;
Choco-Gossip with compressed communication). Appendix D applies the chord (Jensen) inequality (22), valid for lambda in
[0, 1], at lambda' which can exceed 1, and concludes eta(gamma*) <= 1 - gamma* rho/2.

Admissible instance (A symmetric, doubly stochastic and positive semidefinite, as Assumption 3.1 requires): lazy 4-node
ring A = I/2 + adj/4, rho = 1/2, beta = 1, omega = 1. Then gamma* = 2/17, lambda' = 49/34 > 1 and
eta(gamma*) = 1137/1156 > 33/34 = 1 - gamma* rho/2, so the displayed step is false. The conclusion of the lemma is not
claimed false: the script also runs the algorithm exactly on this instance and the rate bound holds there.

Run: `python3 le21_check.py` (standard library only; exact rational arithmetic; exit code 0 when every check is reproduced).
