/-
KappaQK3.lean (problem-web, Conjecture Engine)

Status: Lean verified (2026-12-23). A cluster build compiled this file with no
error and no sorry; the #print axioms output, saved next to this file as
KappaQK3.axioms.txt, lists only propext, Classical.choice and Quot.sound.
Mathlib rev fc4f59e (v4.36.0), toolchain leanprover/lean4:v4.36.0.

Context. B = {(w1, w2) in C^2 : |w1| + |w2| < 1} is the l1-ball. For 0 <= t < 1 the
engine's map is G_t(w) = ((w1 - t)/(1 - t w1), sqrt(1 - t^2) w2 / (1 - t w1)^3)
(Result R4 (iii), proved by two readers; full proof: engine/results/R4.md in this
repository). This file verifies two elementary ingredients of
QK3-A, each as its own theorem. It does NOT formalize the squeezing-function bound
s_B(t, 0) >= sqrt((1 + t^2)/2) itself: Mathlib lacks the squeezing function (and the
invariance-of-domain step for holomorphic maps used to pass from the boundary to the
image). The link from G_t to the expressions below is explained in the docstrings and
is not itself formalized.

What is verified.
(a) `kappa_axis_ineq`: for real t, r with 0 <= t <= 0.477 and 0 <= r <= 1,
      (1 + r) (1 - t r)^4 >= 1 - r.
    This is the outer-radius condition H_t(r) >= 0 of QK3-A: it implies that G_t maps
    the l1-ball into the open unit ball. Proof: monotonicity in t reduces to t = 0.477;
    there H(r) = (1 + r)(1 - 0.477 r)^4 - (1 - r) is checked on [0, 1/4], [1/4, 3/8],
    [3/8, 1/2], [1/2, 1] by exact Bernstein certificates (polynomial identities checked
    by ring, all coefficients nonnegative rationals). Sturm's theorem is not used.
(b) `mobius_normSq`: for real t and complex w,
      |1 - t w|^2 - |w - t|^2 = (1 - t^2)(1 - |w|^2),
    so |phi_t(w)|^2 = 1 - (1 - t^2)(1 - |w|^2)/|1 - t w|^2 for the disc automorphism phi_t.
    `inner_radius_bound`: for real t, r, D with D > 0 and t^2 <= 1,
      1 - (1 - t^2)(1 - r^2)/D + (1 - t^2)(1 - r)^2/D^3 >= (1 + t^2)/2,
    with equality at r = 1/2, D = 1 (`inner_radius_equality`). With r = |w1|,
    |w2| = 1 - r (a boundary point of B) and D = |1 - t w1|^2, the left side equals
    |G_t(w)|^2 (by `mobius_normSq`), so this is the inner-radius identity of QK3-A:
    min over the boundary of B of |G_t|^2 is exactly (1 + t^2)/2.

Supports: candidate Q-K3 (KAPPA well), Theorem QK3-A (ray (t, 0)).
-/
import Mathlib

namespace ProblemWeb.KappaQK3

/-- Nonnegativity of a degree-5 Bernstein form with nonnegative coefficients. -/
theorem bern5_nonneg {u v d0 d1 d2 d3 d4 d5 : ℝ} (hu : 0 ≤ u) (hv : 0 ≤ v)
    (h0 : 0 ≤ d0) (h1 : 0 ≤ d1) (h2 : 0 ≤ d2) (h3 : 0 ≤ d3) (h4 : 0 ≤ d4) (h5 : 0 ≤ d5) :
    0 ≤ d0 * v ^ 5 + d1 * u * v ^ 4 + d2 * u ^ 2 * v ^ 3 + d3 * u ^ 3 * v ^ 2
      + d4 * u ^ 4 * v + d5 * u ^ 5 := by
  have a0 : 0 ≤ d0 * v ^ 5 := mul_nonneg h0 (pow_nonneg hv 5)
  have a1 : 0 ≤ d1 * u * v ^ 4 := mul_nonneg (mul_nonneg h1 hu) (pow_nonneg hv 4)
  have a2 : 0 ≤ d2 * u ^ 2 * v ^ 3 := mul_nonneg (mul_nonneg h2 (pow_nonneg hu 2)) (pow_nonneg hv 3)
  have a3 : 0 ≤ d3 * u ^ 3 * v ^ 2 := mul_nonneg (mul_nonneg h3 (pow_nonneg hu 3)) (pow_nonneg hv 2)
  have a4 : 0 ≤ d4 * u ^ 4 * v := mul_nonneg (mul_nonneg h4 (pow_nonneg hu 4)) hv
  have a5 : 0 ≤ d5 * u ^ 5 := mul_nonneg h5 (pow_nonneg hu 5)
  linarith

/-- Bernstein certificate of `H477` on [0, 1/4]: all six coefficients are nonnegative rationals. -/
theorem H477_nonneg_seg1 (r : ℝ) (h1 : 0 ≤ r) (h2 : r ≤ 1/4) :
    0 ≤ (1 + r) * (1 - 477 / 1000 * r) ^ 4 - (1 - r) := by
  have key : ((1 + r) * (1 - 477 / 1000 * r) ^ 4 - (1 - r)) * ((1/4 : ℝ) - 0) ^ 5 =
      (0 : ℝ) * (1/4 - r) ^ 5 + (23/1000 : ℝ) * (r - 0) * (1/4 - r) ^ 4 + (464587/8000000 : ℝ) * (r - 0) ^ 2 * (1/4 - r) ^ 3 + (812284167/16000000000 : ℝ) * (r - 0) ^ 3 * (1/4 - r) ^ 2 + (4562385457841/256000000000000 : ℝ) * (r - 0) ^ 4 * (1/4 - r) + (446052117841/204800000000000 : ℝ) * (r - 0) ^ 5 := by
    ring
  have hc : (0 : ℝ) < ((1/4 : ℝ) - 0) ^ 5 := by norm_num
  have hm : 0 ≤ ((1 + r) * (1 - 477 / 1000 * r) ^ 4 - (1 - r)) * ((1/4 : ℝ) - 0) ^ 5 := by
    rw [key]
    exact bern5_nonneg (by linarith) (by linarith) (by norm_num) (by norm_num) (by norm_num)
      (by norm_num) (by norm_num) (by norm_num)
  by_contra hneg
  push_neg at hneg
  have := mul_neg_of_neg_of_pos hneg hc
  linarith

/-- Bernstein certificate of `H477` on [1/4, 3/8]: all six coefficients are nonnegative rationals. -/
theorem H477_nonneg_seg2 (r : ℝ) (h1 : 1/4 ≤ r) (h2 : r ≤ 3/8) :
    0 ≤ (1 + r) * (1 - 477 / 1000 * r) ^ 4 - (1 - r) := by
  have key : ((1 + r) * (1 - 477 / 1000 * r) ^ 4 - (1 - r)) * ((3/8 : ℝ) - 1/4) ^ 5 =
      (446052117841/204800000000000 : ℝ) * (3/8 - r) ^ 5 + (15204367006711/2048000000000000 : ℝ) * (r - 1/4) * (3/8 - r) ^ 4 + (16857568870041/2048000000000000 : ℝ) * (r - 1/4) ^ 2 * (3/8 - r) ^ 3 + (12551822191847/4096000000000000 : ℝ) * (r - 1/4) ^ 3 * (3/8 - r) ^ 2 + (2681245416713/16384000000000000 : ℝ) * (r - 1/4) ^ 4 * (3/8 - r) + (2819251412331/32768000000000000 : ℝ) * (r - 1/4) ^ 5 := by
    ring
  have hc : (0 : ℝ) < ((3/8 : ℝ) - 1/4) ^ 5 := by norm_num
  have hm : 0 ≤ ((1 + r) * (1 - 477 / 1000 * r) ^ 4 - (1 - r)) * ((3/8 : ℝ) - 1/4) ^ 5 := by
    rw [key]
    exact bern5_nonneg (by linarith) (by linarith) (by norm_num) (by norm_num) (by norm_num)
      (by norm_num) (by norm_num) (by norm_num)
  by_contra hneg
  push_neg at hneg
  have := mul_neg_of_neg_of_pos hneg hc
  linarith

/-- Bernstein certificate of `H477` on [3/8, 1/2]: all six coefficients are nonnegative rationals. -/
theorem H477_nonneg_seg3 (r : ℝ) (h1 : 3/8 ≤ r) (h2 : r ≤ 1/2) :
    0 ≤ (1 + r) * (1 - 477 / 1000 * r) ^ 4 - (1 - r) := by
  have key : ((1 + r) * (1 - 477 / 1000 * r) ^ 4 - (1 - r)) * ((1/2 : ℝ) - 3/8) ^ 5 =
      (2819251412331/32768000000000000 : ℝ) * (1/2 - r) ^ 5 + (5707505822471/8192000000000000 : ℝ) * (r - 3/8) * (1/2 - r) ^ 4 + (5321397105019/1024000000000000 : ℝ) * (r - 3/8) ^ 2 * (1/2 - r) ^ 3 + (3356302314627/256000000000000 : ℝ) * (r - 3/8) ^ 3 * (1/2 - r) ^ 2 + (1653518754527/128000000000000 : ℝ) * (r - 3/8) ^ 4 * (1/2 - r) + (140644345523/32000000000000 : ℝ) * (r - 3/8) ^ 5 := by
    ring
  have hc : (0 : ℝ) < ((1/2 : ℝ) - 3/8) ^ 5 := by norm_num
  have hm : 0 ≤ ((1 + r) * (1 - 477 / 1000 * r) ^ 4 - (1 - r)) * ((1/2 : ℝ) - 3/8) ^ 5 := by
    rw [key]
    exact bern5_nonneg (by linarith) (by linarith) (by norm_num) (by norm_num) (by norm_num)
      (by norm_num) (by norm_num) (by norm_num)
  by_contra hneg
  push_neg at hneg
  have := mul_neg_of_neg_of_pos hneg hc
  linarith

/-- Bernstein certificate of `H477` on [1/2, 1]: all six coefficients are nonnegative rationals. -/
theorem H477_nonneg_seg4 (r : ℝ) (h1 : 1/2 ≤ r) (h2 : r ≤ 1) :
    0 ≤ (1 + r) * (1 - 477 / 1000 * r) ^ 4 - (1 - r) := by
  have key : ((1 + r) * (1 - 477 / 1000 * r) ^ 4 - (1 - r)) * ((1 : ℝ) - 1/2) ^ 5 =
      (140644345523/32000000000000 : ℝ) * (1 - r) ^ 5 + (465647470887/8000000000000 : ℝ) * (r - 1/2) * (1 - r) ^ 4 + (1100414489933/4000000000000 : ℝ) * (r - 1/2) ^ 2 * (1 - r) ^ 3 + (278498343023/500000000000 : ℝ) * (r - 1/2) ^ 3 * (1 - r) ^ 2 + (967444588251/2000000000000 : ℝ) * (r - 1/2) ^ 4 * (1 - r) + (74818113841/500000000000 : ℝ) * (r - 1/2) ^ 5 := by
    ring
  have hc : (0 : ℝ) < ((1 : ℝ) - 1/2) ^ 5 := by norm_num
  have hm : 0 ≤ ((1 + r) * (1 - 477 / 1000 * r) ^ 4 - (1 - r)) * ((1 : ℝ) - 1/2) ^ 5 := by
    rw [key]
    exact bern5_nonneg (by linarith) (by linarith) (by norm_num) (by norm_num) (by norm_num)
      (by norm_num) (by norm_num) (by norm_num)
  by_contra hneg
  push_neg at hneg
  have := mul_neg_of_neg_of_pos hneg hc
  linarith

/-- H(r) = (1 + r)(1 - 0.477 r)^4 - (1 - r) is nonnegative on [0, 1]. -/
theorem H477_nonneg (r : ℝ) (h0 : 0 ≤ r) (h1 : r ≤ 1) :
    0 ≤ (1 + r) * (1 - 477 / 1000 * r) ^ 4 - (1 - r) := by
  rcases le_total r (1 / 4) with ha | ha
  · exact H477_nonneg_seg1 r h0 ha
  rcases le_total r (3 / 8) with hb | hb
  · exact H477_nonneg_seg2 r ha hb
  rcases le_total r (1 / 2) with hc | hc
  · exact H477_nonneg_seg3 r hb hc
  · exact H477_nonneg_seg4 r hc h1

/-- (a) Outer-radius inequality of QK3-A: for 0 <= t <= 0.477 and 0 <= r <= 1,
(1 + r)(1 - t r)^4 >= 1 - r. -/
theorem kappa_axis_ineq (t r : ℝ) (ht0 : 0 ≤ t) (ht : t ≤ 477 / 1000)
    (hr0 : 0 ≤ r) (hr1 : r ≤ 1) : 1 - r ≤ (1 + r) * (1 - t * r) ^ 4 := by
  have hb : 0 ≤ 1 - 477 / 1000 * r := by linarith
  have htr : t * r ≤ 477 / 1000 * r := mul_le_mul_of_nonneg_right ht hr0
  have hle : 1 - 477 / 1000 * r ≤ 1 - t * r := by linarith
  have hp : (1 - 477 / 1000 * r) ^ 4 ≤ (1 - t * r) ^ 4 := pow_le_pow_left₀ hb hle 4
  have hq : (1 + r) * (1 - 477 / 1000 * r) ^ 4 ≤ (1 + r) * (1 - t * r) ^ 4 :=
    mul_le_mul_of_nonneg_left hp (by linarith)
  have hH := H477_nonneg r hr0 hr1
  linarith

/-- (b1) Modulus identity for the disc automorphism phi_t(w) = (w - t)/(1 - t w):
|1 - t w|^2 - |w - t|^2 = (1 - t^2)(1 - |w|^2) for real t and complex w. -/
theorem mobius_normSq (t : ℝ) (w : ℂ) :
    Complex.normSq (1 - (t : ℂ) * w) - Complex.normSq (w - (t : ℂ)) =
      (1 - t ^ 2) * (1 - Complex.normSq w) := by
  simp only [Complex.normSq_apply, Complex.sub_re, Complex.sub_im, Complex.mul_re,
    Complex.mul_im, Complex.ofReal_re, Complex.ofReal_im, Complex.one_re, Complex.one_im]
  ring

/-- (b2) Inner-radius bound of QK3-A on the boundary of the l1-ball, in the variables
r = |w1|, |w2| = 1 - r, D = |1 - t w1|^2:
1 - (1 - t^2)(1 - r^2)/D + (1 - t^2)(1 - r)^2/D^3 >= (1 + t^2)/2. -/
theorem inner_radius_bound (t r D : ℝ) (hD : 0 < D) (ht : t ^ 2 ≤ 1) :
    (1 + t ^ 2) / 2 ≤ 1 - (1 - t ^ 2) * (1 - r ^ 2) / D + (1 - t ^ 2) * (1 - r) ^ 2 / D ^ 3 := by
  have hD0 : D ≠ 0 := hD.ne'
  have hD3 : 0 < D ^ 3 := pow_pos hD 3
  have hE : 0 ≤ D ^ 3 - 2 * (1 - r) * (1 + r) * D ^ 2 + 2 * (1 - r) ^ 2 := by
    have key : (2 * D ^ 2 + 2) * (D ^ 3 - 2 * (1 - r) * (1 + r) * D ^ 2 + 2 * (1 - r) ^ 2) =
        ((2 * D ^ 2 + 2) * (1 - r) - 2 * D ^ 2) ^ 2 + 2 * D ^ 3 * (D - 1) ^ 2 := by
      ring
    have hc : 0 < 2 * D ^ 2 + 2 := by positivity
    have hr : 0 ≤ ((2 * D ^ 2 + 2) * (1 - r) - 2 * D ^ 2) ^ 2 + 2 * D ^ 3 * (D - 1) ^ 2 :=
      add_nonneg (sq_nonneg _) (mul_nonneg (mul_nonneg (by norm_num) hD3.le) (sq_nonneg _))
    by_contra hneg
    push_neg at hneg
    have := mul_neg_of_pos_of_neg hc hneg
    linarith
  have hid : 1 - (1 - t ^ 2) * (1 - r ^ 2) / D + (1 - t ^ 2) * (1 - r) ^ 2 / D ^ 3
      - (1 + t ^ 2) / 2 =
      (1 - t ^ 2) * (D ^ 3 - 2 * (1 - r) * (1 + r) * D ^ 2 + 2 * (1 - r) ^ 2) / (2 * D ^ 3) := by
    field_simp
    ring
  have hnn : 0 ≤ (1 - t ^ 2) * (D ^ 3 - 2 * (1 - r) * (1 + r) * D ^ 2 + 2 * (1 - r) ^ 2)
      / (2 * D ^ 3) :=
    div_nonneg (mul_nonneg (by linarith) hE) (by positivity)
  linarith

/-- Equality case of (b2): at r = 1/2, D = 1 the value is exactly (1 + t^2)/2. -/
theorem inner_radius_equality (t : ℝ) :
    1 - (1 - t ^ 2) * (1 - (1 / 2 : ℝ) ^ 2) / 1 + (1 - t ^ 2) * (1 - (1 / 2 : ℝ)) ^ 2 / 1 ^ 3
      = (1 + t ^ 2) / 2 := by
  ring

end ProblemWeb.KappaQK3

#print axioms ProblemWeb.KappaQK3.kappa_axis_ineq
#print axioms ProblemWeb.KappaQK3.mobius_normSq
#print axioms ProblemWeb.KappaQK3.inner_radius_bound
#print axioms ProblemWeb.KappaQK3.inner_radius_equality
