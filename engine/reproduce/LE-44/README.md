# LE-44 reproduce

Literature error LE-44: Y. Chen, L. Zhao, "Decentralized design of consensus protocols with minimal communication links based on directed spanning tree", arXiv:2603.16182v1 [math.OC] (17 Mar 2026). Display defining (||A^{-1}||)^{-1} right before Theorem 3 (p. 4); protocol (19)-(20) and Theorem 3, conditions (22)-(23) (p. 4); Example 2 (pp. 4-5). Original PDF: arXiv v1 checked; no journal version found. A conference paper with the same title and authors exists (2023 35th Chinese Control and Decision Conference (CCDC), DOI 10.1109/CCDC58219.2023.10327639); it was not opened.

The display right before Theorem 3 writes (||A^{-1}||)^{-1} = min_i sum_j |a_ij| (minimum absolute row sum). For the induced infinity norm this identity is false. Theorem 3 is correct when read with the intended induced norm (block Gershgorin theorem of Feingold and Varga); the error is in the stated formula.

Run (Python 3 with numpy; numpy is used only for a floating-point cross-check, all decisions use exact fractions; under one second):

    python3 -I le44_check.py

What is checked:
1. (a) The identity: M = [[1,1],[1,1]] is singular, so (||M^{-1}||)^{-1} = 0, but its minimum row sum is 2; M = [[1,2],[2,1]]: 1 versus 3.
2. (b), (b2) Why the formula matters: with the stated formula, the conditions (22)-(23) hold for the paper's agent model (A = [[0,1],[-1,0]], B = [1,1]^T, unit weights) in an N = 2 and an N = 3 case, yet the closed loop is not Hurwitz (negative constant term of the exact characteristic polynomial, exact Routh test), with the sign of protocol (4) and with the sign printed in (20). With the true induced norm the same gains violate the conditions, as they must.
3. (c) Example 2: at lambda = 0 the true values (||D_i^{-1}||_inf)^{-1} of the five diagonal blocks are 5/9, 13/25, 1/2, 1/2, 1/2 against right-hand sides 2, 2, 3, 2, 1, so the printed gains do not satisfy (22)-(23) with the true norm; the printed closed-loop matrix is nevertheless Hurwitz (exact Routh test) for K_6 = [1,0] and K_6 = 0.

Not claimed: that Theorem 3 with the induced norm is false, or that Example 2 fails to reach consensus.

The last line is ALL DONE. Expected output: OUTPUT.txt.

Checked independently by two AI agents with their own code; not peer reviewed.
