# LE-40 reproduce

Literature error LE-40 (minor): D. G. de Oteyza, T. Frederiksen, "Carbon-based nanostructures as a versatile platform for tunable pi-magnetism", J. Phys.: Condens. Matter 34, 443001 (2022), arXiv:2206.12981v1, Sec. 3.2, Eq. (18). The review states the counting rule eta = 2 alpha - N (eta = nullity of the nearest-neighbour tight-binding matrix, alpha = maximum number of mutually non-adjacent sites, N = number of sites) without a hypothesis. It holds for benzenoids and other bipartite graphs with no cycles of length 4k, but not in general.

Run (Python 3 standard library only, under one second):

    python3 -I le40_check.py

What is checked (exact rank over Q, alpha by exhaustive branching):
1. Rings C_N, 3 <= N <= 13: the rule holds only for N = 6 and 10. C4, C8, C12 have eta = 2 but 2 alpha - N = 0; for odd rings the right side is -1.
2. All labelled bipartite graphs with N <= 6: the smallest counterexample is the 4-cycle (N = 4); eta >= 2 alpha - N in every case.
3. Carbon-type examples: the one-vacancy honeycomb cluster of LE-39 (a 12-cycle, eta = 2, 2 alpha - N = 0) and the C20 fullerene (dodecahedron: eta = 4, alpha = 8, 2 alpha - N = -4). Control: naphthalene, eta = 0 = 2 alpha - N.

Not claimed: that any result of the review is wrong; its worked examples are benzenoids, where the rule holds.

Each check prints a PASS line; the last line is ALL PASS. Expected output: OUTPUT.txt.

Checked independently by two AI agents with their own code; not peer reviewed.
