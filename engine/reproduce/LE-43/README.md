# LE-43 reproduce

Literature error LE-43: H. Lyu, "Synchronization of finite-state pulse-coupled oscillators", Physica D 303 (2015) 28-38, DOI 10.1016/j.physd.2015.03.007; preprint arXiv:1407.1103v3. Theorem 2 (p. 29), bound (2) (p. 30); Definition 1 (p. 29); Sec. 3 and Fig. 6 (p. 32). Original PDF: journal version checked, arXiv v3 checked.

Theorem 2 states that every path is n-synchronizing for all n >= 3 and that, for a path P of m vertices, the maximum synchronization time T_P(m) satisfies bound (2): n(n/2 - 1 + m) <= T_P(m) <= (m - 1)(n^2/2 + 2n - 2). The lower bound is false.

Run (Python 3 standard library only, under one second):

    python3 -I le43_check.py

What is checked (exhaustive over all n^m initial configurations, exact integer arithmetic, the map of Definition 1 applied literally):
1. Hand example: n = 3, m = 2, configuration (1, 2). Vertex 1 is at the blinking state b(3) = 1 and advances; vertex 2 is ahead of b with a neighbour at b and holds; the next configuration (2, 2) is synchronised after 1 step, while n(n/2 - 1 + m) = 7.5.
2. n = 3: T_P(m) = 3(m - 1) for m = 2..8, below the lower bound 3m + 1.5 for every m checked (the gap is 4.5). n = 4: T_P(m) = 6, 13, 17, 21, 25, 29, 33 for m = 2..8, all below n(n/2 - 1 + m). m = 2: T_P(2) = n(n - 1)/2 for n = 3..8, always below the bound. n = 5, m = 2, 3 and n = 6, m = 2, 3 also fail; n = 5, m = 4, 5 and n = 6, m = 4 satisfy it.
3. The upper bound in (2) holds in every case checked.
4. The configuration named in the proof (one end vertex at b(n), all others at n - 1) for n = 6 on the path of Fig. 6 takes 49 steps on 8 vertices (55 on 9), not 6(6/2 - 1 + 8) = 60.

Not claimed: that the paths are not n-synchronizing, that T_P(m) is not linear in m, or that the upper bound fails; all three are consistent with our computation.

Each check prints a PASS line; the last line is ALL PASS. Expected output: OUTPUT.txt.

Checked independently by two AI agents with their own code; not peer reviewed.
