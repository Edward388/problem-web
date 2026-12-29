# R60 checkers: error balls B(9,2,1,0), B(10,2,1,0), B(5,2,2,0), B(7,2,2,0) do not tile (pair-correlation LP)

Run from this folder. Requirements: Python 3; lpcert.py also needs numpy and scipy (HiGHS LP solver); checkcert.py and
symcheck.py use the standard library only. The proof and the lemma are in ../R60.md. A certificate file lists lines
"EQ a1,...,as y": the equation sum_{b in B} F(v - b) = 1 at v = (a1,...,as,0,...,0) with rational multiplier y.
"VALID (no tiling)" means sum y exceeds the maximum M of the combined left side over the allowed values, which proves that B
does not tile. lpcert.py, checkcert.py and the certificates are copied unchanged from the working record; their docstrings
mention "FAMILY.md Lemma 1", which is the lemma written out in ../R60.md.

## Produce a certificate (first program; arguments n t k lo hi S m OUT)
    python3 lpcert.py 9 2 1 -2 3 9 9 out.txt      # B(9,2,1,0): INFEASIBLE, gap 15517/65536 (about 20 s)
    python3 lpcert.py 10 2 1 -3 4 10 2 out.txt    # B(10,2,1,0): gap 333/32768
    python3 lpcert.py 5 2 2 -2 3 7 7 out.txt      # B(5,2,2,0): gap 75/64
    python3 lpcert.py 7 2 2 -2 3 99 2 out.txt     # B(7,2,2,0): gap 389/4096
    python3 lpcert.py 5 2 1 -3 4 99 3             # control (tiles): FEASIBLE
    python3 lpcert.py 11 2 2 -2 3 99 2            # control (tiles, 243 points): FEASIBLE
V = orbit representatives with entries in [lo,hi], at most S nonzero, at most m entries outside {-1,0,1}.

## Check a certificate (second program, exact, standard library)
    python3 -I checkcert.py 9 2 1 certs/cert_9_2_1_-2_3_9_9.txt
    python3 -I checkcert.py 10 2 1 certs/cert_10_2_1_-3_4_10_2.txt
    python3 -I checkcert.py 5 2 2 certs/cert_5_2_2_-2_3_7_7.txt
    python3 -I checkcert.py 7 2 2 certs/cert_7_2_2_-2_3_99_2.txt
Second proofs: cert_4_2_1_..., cert_6_2_1_..., cert_7_2_1_..., cert_8_2_1_..., cert_4_2_2_..., cert_6_2_2_..., and
cert_5_3_1_... (two certificates) with the matching n t k.

## Check without the permutation averaging (third program, results writer)
    python3 -I symcheck.py 7 2 2 certs/cert_7_2_2_-2_3_99_2.txt   # about 6 s
One unknown per pair {d,-d}; each equation is expanded over all distinct coordinate permutations of v. Same gap as
checkcert.py for every certificate with n <= 8; for n = 9, 10 it runs longer than 30 seconds (not run to the end).

## Outputs
checks.txt: the outputs of all three programs on all certificates, 2026-12-29.
