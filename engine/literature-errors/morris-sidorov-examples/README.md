# Two numerical values in Morris and Sidorov's Examples 8.12 and 8.13 (devil's staircase of joint spectral radii)

**Source.** I. D. Morris and N. Sidorov, "On a devil's staircase associated to the joint spectral radii of a family of pairs of matrices",
J. Eur. Math. Soc. 15 (2013) 1747–1782 ([doi:10.4171/JEMS/402](https://doi.org/10.4171/JEMS/402)), Sec. 8, Examples 8.12 and 8.13; also
[arXiv:1107.3506](https://arxiv.org/abs/1107.3506) v1 (18 Jul 2011), v2 and v3 (10 Jun 2013), Examples 8.12 and 8.13 with the same text.
Read in the journal PDF and in the TeX source of all three arXiv versions.

**Setting.** A0 = [[1,1],[0,1]], A1 = [[1,0],[1,1]] and the pair {A0, α A1}, α ≥ 0 (their (1.1)). r(α) is the proportion of the letter 1 in
the extremal (Sturmian) orbits. For irrational γ, Theorem 2.3(iii) and Theorem 2.5 say that r^{-1}(γ) is a single point α_γ, given by the limit
and infinite product (2.2), and {A0, α_γ A1} does not have the finiteness property. Remark 8.8 gives the same limit with traces in place of
spectral radii, (8.16).

**Printed.** Example 8.11: γ = √5 − 2, α = 0.4596704785... Example 8.12: γ = 2^{1/3} − 1 = [3, 1, 5, 1, 1, 4, 1, 1, 8, 1, ...], α = 0.5587336687...
Example 8.13: γ = (e − 2)/(e − 1) = 0.4180232931... = [2, 2, 1, 1, 4, 1, 1, 6, 1, 1, 8, ...], α = 0.7904851693...
The examples are introduced as "new explicit parameters α such that the system {A0, αA1} does not possess the finiteness property".
The paper does not say how the values were computed.

**Found.** Example 8.11 is right. In Examples 8.12 and 8.13 the printed α is not α_γ:
- α_γ for γ = 2^{1/3} − 1 is 0.558733655142443777545299960870...; the printed 0.5587336687... is off from the 8th significant digit (by 1.4e−8).
- α_γ for γ = (e − 2)/(e − 1) is 0.789827179451272139203914127082...; the printed 0.7904851693... is off from the 4th significant digit (by 6.6e−4).
- The printed values do not even lie in the set where r is irrational. Every α in [0.5587336687, 0.5587336688] lies in the interval r^{-1}(6/23)
  = [0.55873365514244..., 0.55873379880186...], and every α in [0.7904851693, 0.7904851694] lies in r^{-1}(3/7) = [0.78982751725696..., 0.79810407911167...]
  (Theorem 2.3(ii)). So for the printed values the pair has the finiteness property (the products for the words of 6/23 and 3/7 attain the joint
  spectral radius), the opposite of what the examples are given for.
- Likely cause (our reconstruction): both printed values agree in all ten printed digits with the trace formula (8.16) stopped at n = 4,
  (τ_4^{q_5} / τ_5^{q_4}), which gives 0.55873366874660... and 0.79048516933871...; (8.16) has not yet converged there. From n = 5 on, (8.16)
  and (2.2) both give the values above. For Example 8.11 the same truncation already agrees to more than ten digits, which is why it is right.
  The results of the paper are not affected; only the two numerical values are.

**Method.** Three scripts, standard library only (fractions, decimal), written for this check:
- [`literr_ms_bracket.py`](literr_ms_bracket.py) does not use the product formula. It uses only that S(p/q) = (1/q) log ρ(A(w_{p/q})) is concave and
  α_γ = exp(−S'(γ)) (Theorem 2.5 and its proof). Words come from the floor formula w_k = ⌊(k+1)p/q⌋ − ⌊kp/q⌋, products are exact integer matrices, and two chords
  on each side of γ (Farey neighbours with denominator ≤ 2000) bracket α_γ. The bracket has width below 10^{−80}; it contains HMST's 29-digit α_* and the
  printed value of Example 8.11, and excludes the printed values of 8.12 and 8.13.
- [`literr_ms_plateau.py`](literr_ms_plateau.py) computes the intervals r^{-1}(p/q) by Theorem 2.3(ii) (it reproduces the paper's Table 1 for 1/2, 1/3, 2/5, 3/7, 1/4),
  finds the ones containing the printed values, and, independently of the theorems of the paper, searches all words of length ≤ 12 at α = 0.7904851693: the best
  ρ(A_α(w))^{1/|w|} is attained by 0010101 (ratio 3/7).
- [`literr_ms_truncation.py`](literr_ms_truncation.py) prints the partial values of (2.2) and (8.16) for n = 0, ..., 6.

Before this check our conjecture engine had found the same two differences with two other programs (the product (2.2) and a bisection on α by the plateau formula),
which give the same α_γ to 16 digits.

**Run.** `python3 literr_ms_bracket.py 2000`, `python3 literr_ms_plateau.py table`, `python3 literr_ms_plateau.py locate 0 0.5587336687 0.5587336688 120`,
`python3 literr_ms_plateau.py locate 0 0.7904851693 0.7904851694 60`, `python3 literr_ms_plateau.py brute 12 0.7904851693 0.789827179451272`, `python3 literr_ms_truncation.py`
(each under a few seconds). Output: [`output.txt`](output.txt).

**Not known to us.** How the authors computed the values; we did not look for an erratum beyond the three arXiv versions and the journal page.

Found by the conjecture engine while checking the first case of its question on algebraic parameters without the finiteness property.
We have not contacted the authors.
