# Four point vortices on the sphere: "zero total vorticity" where the integrability theorem needs zero momentum

**Status: unresolved discrepancy** (not a confirmed error). See "What is not shown" below.

**Source.** B. Khesin, G. Misiolek and A. Shnirelman, "Geometric hydrodynamics in open problems", Arch. Ration. Mech. Anal. 247 (2023) 15
([doi:10.1007/s00205-023-01848-x](https://doi.org/10.1007/s00205-023-01848-x)), Sec. 10.2 "Finite-Dimensional Approximations", pp. 25-26 of the
journal-layout author PDF; the same sentence is in [arXiv:2205.01143](https://arxiv.org/abs/2205.01143) v2, Sec. 10.2.
Compared with: K. Modin and M. Viviani, [arXiv:2003.00716](https://arxiv.org/abs/2003.00716) v3, Theorem 2 (proof in Sec. 5.1) and Theorem 4.
Both papers were opened and the passages read.

**Setting.** N = 4 point vortices with strengths Gamma_1, ..., Gamma_4 on the round sphere S^2, with the Kirchhoff (Kirchhoff-Routh) Hamiltonian.
Two different quantities: the circulation (total vorticity of the vortices) sum Gamma_i, a number, and the momentum J = sum Gamma_i x_i, a vector in R^3
(x_i the positions on the unit sphere). On S^2 neither condition implies the other: generic configurations with sum Gamma_i = 0 have J != 0, and J = 0 is
possible with all Gamma_i > 0.

**Printed.** In a survey remark inside running text (not a theorem and not one of the paper's problems), the paper writes that integrability
"still holds for 4 vortices at zero total vorticity on the sphere S^2", and, in the same sentence, the planar case is stated
"at zero total vorticity and momentum on the plane R^2". The sentence cites [80, 81, 158] of the journal version (arXiv: [79, 152]);
it does not cite Modin-Viviani there. Two sentences later the paper states the sphere condition differently: 4 vortex blobs on the sphere
"provided that the initial angular momentum was zero".

**Found.**
- The known integrability theorem for N = 4 on S^2 (Modin-Viviani, Theorem 2, titled "S2 with vanishing momentum") needs J = 0, not sum Gamma_i = 0.
  The planar clause of the sentence (circulation and momentum both zero) matches their Theorem 4 exactly; the sphere clause has a different condition.
- In the same sentence "total vorticity" (plane) is listed separately from "momentum", so it cannot be read as the momentum vector on the sphere.
- At sum Gamma_i = 0 with J != 0, SO(3) symmetry reduction leaves a 4-dimensional reduced space, so symmetry gives no integrability there
  (exact computation below); on {J = 0} the reduced space is 2-dimensional, which is the Modin-Viviani case.
- Numerics at sum Gamma_i = 0 (generic positions, strengths of signs (+, +, -, -)): 20 of 24 orbits are classified chaotic, 4 regular, 0 undecided,
  under a decision rule fixed before the runs.
- The paper itself gives the zero-momentum condition two sentences later, so the paper is not consistent on this point.
- Likely cause (our reconstruction, not confirmed): the condition was carried over from the planar case, where zero circulation is one of the two conditions.

**Method.** Two independent ways, plus a separate reader.
- [`dcount_exact.py`](dcount_exact.py) (standard library, exact rational arithmetic, no floating point): at rational points of (S^2)^N it computes the
  rank of dJ and of the bracket matrix B_ab = {J_a, J_b}, checks entrywise that B = +-(eps_abc J_c), and the reduced dimension d = 2N - 2 rank dJ + rank B.
  Result ([`dcount_out.txt`](dcount_out.txt)): d = 4 for N = 4 with sum Gamma_i = 0 and J != 0 (5 configurations) and with generic positive strengths (5);
  d = 2 for N = 4 with J = 0 exactly (3 configurations) and for N = 3 (3). The circulation does not enter the SO(3) reduction.
- [`vortlyap_b.c`](vortlyap_b.c) (C, floating point): largest Lyapunov exponent by the two-trajectory Benettin method, adaptive DOPRI5, T = 2000,
  energy and momentum drift recorded per orbit. [`judge_r59b.py`](judge_r59b.py) classifies each orbit as chaotic, regular or undecided
  (undecided whenever the drift exceeds its threshold or a run did not finish) and checks predictions written before the runs.
  Group `s2z` is the case of this entry (seeds 2080-2082, 8 orbits each). Calibration groups in the same run: S^2, N = 4 generic (known chaotic):
  13 of 24 chaotic; S^2, N = 3 (integrable): 0 of 24 chaotic; RP^2, N = 4 at zero momentum (integrable): 0 of 24 chaotic. The other `rp2` rows belong to
  a different question of ours and are not used here. Output: [`run_out_b.txt`](run_out_b.txt), judgment: [`judge_out_b.txt`](judge_out_b.txt).
- A separate reader, given only the mathematical statement (no paper, no code), proved integrability on {J = 0} and left the case sum Gamma_i = 0 undecided.

**Run** (from this folder; each command takes seconds to under a minute):
- `python3 -I dcount_exact.py` (compare with `dcount_out.txt`)
- `cc -O2 -o vortlyap_b vortlyap_b.c -lm`
- `for s in 2080 2081 2082; do echo "CHUNK s2z 4 -1 $s 8"; ./vortlyap_b s2z 4 -1 $s 8 2000; done > run_z.txt`
  (arguments: surface, N, level (-1 = generic), seed, number of orbits, T; the lines match the `s2z` lines of `run_out_b.txt`)
- `python3 -I judge_r59b.py run_z.txt` (the `s2z` row and prediction Z), or `python3 -I judge_r59b.py run_out_b.txt` for all groups.
  Other groups are produced the same way: `./vortlyap_b SURF N LEVEL SEED 8 2000` with the values on the `CHUNK` lines of `run_out_b.txt`.

**What is not shown.**
- Non-integrability of four vortices on S^2 at sum Gamma_i = 0 is not proved. The exact count shows only that symmetry reduction gives nothing there,
  and the chaos is numerical. So we record a discrepancy between the printed condition and the source theorem, not a refuted statement.
- The cause (a slip from the planar case) is our reconstruction.
- The works cited in the sentence ([80, 81, 158]: Kozlov-Treschev I, II and Ziglin 1982) were not opened; we know only their titles.

Found by the conjecture engine while reading the literature for its question on counting integrable vortex configurations.
We have not contacted the authors.
