# LE-45 reproduce

Literature error LE-45: M. Santos Gutierrez, M. D. Chekroun, I. Koren, "Dynamical regimes of CCN activation in adiabatic air parcels", arXiv:2405.11545v1 [physics.ao-ph] (19 May 2024). Model (SRKa)-(SRKb) in Sec. 2; Table 1; Sec. 3; Fig. 3 caption; App. B, Eq. (B1). Original PDF: arXiv v1 checked; no journal version found.

Three slips, none of which changes a conclusion of the paper:
1. (B1), first line, entry (2,2) of the Jacobian in the variables (S, x = r^2) is printed as 3DB r0^-5 - DA r0^-3; direct differentiation gives DA r0^-3 - 3DB r0^-5 (opposite sign). The second line of (B1), D r0^-3 (3/(tau alpha) - 2A), is the correct value, and the trace, determinant (B3) and alpha_max = 4A^3 D/(243 B^2) follow from the correct value.
2. Fig. 3 caption, case B (tau^-1 = 1.2e-3 %/s): the printed eigenvalue 0.004 +- 0.168i has an imaginary part ten times too large; the computed value is 0.003955 +- 0.016871i.
3. Fig. 3 caption, case C (tau^-1 = 1.4e-3 %/s): the caption repeats the case-B value; the computed pair is -0.003539 +- 0.006196i (stable), in agreement with the text, which says the parcel equilibrates in this case.

Parameters as printed: A = 1.4e-3 um, B = 3.5e-4 um^3, D = 50 um^2/s, alpha = 0.011 1/(um s); caption tau^-1 in %/s divided by 100.

Run (Python 3; le90_srk_eig.py also uses numpy for a bisection grid; each under one second):

    python3 -I le90_srk_eig.py     # first check (finder)
    python3 -I chk90_own.py        # second, independent check (exact rationals, 40-digit decimals)

Expected outputs: le90_srk_eig.out and chk90_own.out. Both give the same eigenvalues for cases A, B, C and the same trace zeros tau^-1 = 1.08423e-3 and 1.34671e-3 %/s (case B inside the unstable window, case C outside). chk90_own.py also prints the (2,2) entry from both lines of (B1) next to its own derivative.

Not an error (different model): the equilibrium and limit cycle belong to the reduced model (3), in which the condensation rate r (S - f(r)) is replaced by r S; the authors state this reduction in Sec. 2. With the unreduced rate, S + alpha r^3/(3D) grows exactly like tau^-1 t, so there is no equilibrium and no periodic orbit. We record this only as a remark.

Not claimed: the small difference in the imaginary part for case A (0.00529 versus printed 0.0056), or any error in the regimes, Propositions 1-2 or alpha_max.

Checked independently by two AI agents with their own code; not peer reviewed.
