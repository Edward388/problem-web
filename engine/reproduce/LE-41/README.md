# LE-41 reproduce

Literature error LE-41: Y. Liu, C. Lageman, B. D. O. Anderson, G. Shi, "An Arrow-Hurwicz-Uzawa type flow as least squares solver for network linear equations", Automatica 100 (2019) 187-193, DOI 10.1016/j.automatica.2018.10.007; preprint arXiv:1701.03908v1. Theorem 1(i) (p. 189) and Theorem 3(i) (p. 192) state that the flow (5) and its Euler discretisation (19) converge to the least squares solution if span(h_i : i in I_alpha) = R^m for every complex eigenvector alpha of the graph Laplacian L; the abstract calls this condition necessary and sufficient. The condition is not sufficient when L has a repeated nonzero eigenvalue.

Run (Python 3 standard library only, under one second):

    python3 -I le41_check.py

What is checked (integer and exact rational arithmetic, no floating point):
1. Complete graph K3, m = 2, rows h_1 = (1,0), h_2 = (0,1), h_3 = (1,1): N > m, rank H = 2, and the hypothesis of Theorem 1(i) holds (every eigenvector has at least two nonzero entries and every pair h_i, h_j spans R^2).
2. b = ((0,-1), (1,0), (-1,1)) has sum zero, so (L kron I_2) b = 3 b, and h_i^T b_i = 0 for each i. Hence x(t) = 1 kron y* + cos(3t) b is a solution of (5) that does not converge; the 12 x 12 system matrix M has the purely imaginary eigenvalue 3i with eigenvector [b; -i b].
3. For (19), the Euler map multiplies the squared norm on span{[b;0],[0;b]} by exactly 1 + 9 eps^2 at every step (full 12-dimensional iteration, eps = 1/10 and 1/1000, 20 steps), so the iteration diverges for every eps > 0, while the eps* of Theorem 3 is positive.

Not claimed: that Theorem 1(ii) (necessity) is wrong.

The script ends with ALL PASS. Expected output: OUTPUT.txt.

Checked independently by two AI agents with their own code; not peer reviewed.
