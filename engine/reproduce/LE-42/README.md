# LE-42 reproduce

Literature error LE-42 (minor): Y. Liu, C. Lageman, B. D. O. Anderson, G. Shi, "An Arrow-Hurwicz-Uzawa type flow as least squares solver for network linear equations", Automatica 100 (2019) 187-193, DOI 10.1016/j.automatica.2018.10.007; preprint arXiv:1701.03908v1. Sec. 3.3, [Ring Graph] case (ii), p. 191: for the ring (cycle) with N = 3l vertices, every eigenvector in S_L (the complex eigenvectors of the Laplacian) is said to have at most l zero entries, hence min |I_alpha| = 2N/3. This fails whenever 12 divides N.

Run (Python 3 standard library only, under one second):

    python3 -I le42_check.py

What is checked (integer arithmetic):
1. N = 12 (l = 4): alpha = (1,0,-1,0,1,0,-1,0,1,0,-1,0), the cosine column of the paper's eigenvector basis (18) with k = 3, satisfies L alpha = 2 alpha and has 6 zero entries (so |I_alpha| = 6 < 8 = 2N/3).
2. N = 24, 36, 48, 60: the same pattern is an eigenvector with N/2 zero entries, more than l = N/3.
3. Among N divisible by 3 with N <= 60, the maximal number of zeros of a Laplacian eigenvector of the cycle exceeds l exactly for N = 12, 24, 36, 48, 60.

Not claimed: anything about the other cases of the ring example or the paper's theorems.

The script ends with ALL PASS. Expected output: OUTPUT.txt.

Checked independently by two AI agents with their own code; not peer reviewed.
