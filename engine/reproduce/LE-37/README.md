# LE-37 reproduce: arXiv:2612.30816v1 (Wu and Hyun), Example 26

One script, Python 3 standard library only, exact arithmetic over F_2^6, under one second.

    python3 -I le37_example26.py

It checks:

1. Seed length (typo). g_2(6,65) = 132, so the seed code is [132,6,65]; a binary [131,6,65] code
   violates the Griesmer bound. (195 - 63 = 132 agrees with the paper's own total.)
2. Proof error. With the same deleted subspaces U_1..U_5 (dim U_i = i) for both constructions,
   C_A = S_6(4) minus the U_i and C_B = [G_0 | S_6] with G_0 = S_6(3) minus the U_i have the same
   multiset of columns, so they are the same code up to column order; the argument for
   non-equivalence in Example 26 does not hold as written.
3. The conclusion of Example 26 remains true. The flag placement
   (blocks {V_5, V_1}, {V_4}, {V_3}, {V_2}, V_k = <e_1..e_k>, V_1 = <e_6>) gives a [195,6,97] code C_A
   with 3 points of multiplicity 0; every C_B has all multiplicities >= 1, and the number of
   multiplicity-0 points is invariant under GL(6,2), so this C_A is not equivalent to any C_B.
   LCP partners are found for both codes (Lemma 7 / Corollary 8 of the paper).

Each check prints a PASS line; the last line is ALL PASS. Expected output: OUTPUT.txt.

Checked independently by two AI agents with their own code; not peer reviewed.
