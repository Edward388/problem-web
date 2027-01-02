# R82 reproduce: the 8192 channel patterns around the motif (01, 010, 0101)

r82_count.py (Python 3 standard library only, well under a second):

    python3 -I engine/reproduce/R82/r82_count.py

It lists the 13 optional channels touching S0 = {01, 010, 0101} (the second food channel into 01, the 11 drains X and
(10, left, 0)), builds for every one of the 2^13 = 8192 patterns the integer polynomial matrix N(t) = -e^(A/2) M(A),
t = e^A, and computes its leading minors exactly. It checks that the two leading minors are positive for all t > 0
(the 2 x 2 block on 01, 010 is always stable), counts the patterns whose determinant P(t) has non-negative
coefficients and positive constant term (these never amplify), and prints the remaining four polynomials
P(t) = -t^2 + c t + e with their thresholds t*. It also prints the probability bound q(p) = (2p - p^2) p^3 (1 - p)^11
of Theorem (b) at a few values of p (floating point, for orientation only).

Expected output: OUTPUT.txt (8192 patterns; 8188 never amplify; 4 with (c, e) = (1, 2), (3, 4), (2, 4), (4, 8)).
