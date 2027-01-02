# LE-39 reproduce

Literature error LE-39: N. Weik, J. Schindler, S. Bera, G. C. Solomon, F. Evers, "Graphene with vacancies: supernumerary zero modes", Phys. Rev. B 94, 064204 (2016), DOI 10.1103/PhysRevB.94.064204 (arXiv:1603.00212v3), Eq. (2). The paper states the equality zeta = N - 2 N_db for the number zeta of zero modes of the uniform nearest-neighbour hopping matrix on the honeycomb lattice (N sites, N_db = maximum number of double bonds = maximum matching). The inequality zeta >= N - 2 N_db (Eq. (1)) is true; the equality is false for honeycomb clusters with a vacancy and for honeycomb tori.

Run (Python 3 standard library only, about 15 seconds):

    python3 -I le39_check.py

Method: the graph is bipartite, so rank H = 2 rank B with B the biadjacency matrix, and zeta = N - 2 rank B. Since rank B is at most the maximum matching, zeta >= N - 2 N_db always. Every failure printed uses the exact rank over Q (fractions). In the exhaustive search a "no failure" verdict uses the rank modulo the prime 2^61 - 1, which is rigorous in that direction (rank mod p <= rank over Q <= N_db).

What is checked:
1. Smallest counterexample: phenalenyl (three hexagons around one site, 13 sites) minus its central site. The 12 remaining sites induce a 12-cycle; N = 12, N_db = 6, N - 2 N_db = 0, zeta = 2. Control: phenalenyl itself, zeta = 1 = N - 2 N_db.
2. All connected induced honeycomb clusters (fixed site animals) with at most 13 sites (110,194 at 13 sites): the only failures are the two orientations of that 12-cycle.
3. Pristine m x m honeycomb tori: N - 2 N_db = 0, but zeta = 4 for m = 3, 6, 9 (zeta = 0 for the other m <= 9).
4. Tori with two vacancies on each sublattice and 3 not dividing m (4 x 4, 5 x 5, 7 x 7): N - 2 N_db = 0, zeta = 2.
5. Sanity check: on all benzenoids (hole-free unions of hexagons) up to 7 hexagons the equality holds, as the cited benzenoid theorem states.

Not claimed: that any numerical result of the paper is wrong. The counterexample shape (rings of length 4k, vacancy patterns with extra zero modes) is known from earlier work; see the entry.

Each check prints a PASS line; the last line is ALL PASS. Expected output: OUTPUT.txt.

Checked independently by two AI agents with their own code; not peer reviewed.
