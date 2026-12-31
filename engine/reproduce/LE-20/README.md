# LE-20 reproduce

Check for the literature error LE-20: Theorem 5 of arXiv:2607.28168v1 (Zhao; leader selection for strong structural
controllability in matrix-weighted networks). Eq. (5) defines the SSC dimension as a minimum over all admissible nonzero
weights; Theorem 5 says that Phase I plus Phase II give full SSC (dimension n d).

Instance (conventions of the paper's Section 6): d = 2, A = [[0,1],[-1,-2]], undirected path 1-2-3-4 with edge blocks
w_ij [[1,1],[-1,1]], leader {2}. Both phases pass (one source component; the WL partition is discrete), but for
w = (1, 3, 2) the controllability matrix has rank 6 < 8. Certificate: v = (-3, 0, 1, 2) is an eigenvector of the weighted
scalar path Laplacian that vanishes at the leader, and span{v kron e1, v kron e2} is a left-invariant subspace annihilating
the input matrix. Control: w = (1, 1, 1) gives rank 8.

Run: `python3 le20_check.py` (standard library only; exact rational arithmetic; exit code 0 when every check is reproduced).
