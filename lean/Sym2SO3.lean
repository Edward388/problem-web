/-
Sym2SO3.lean (problem-web, Conjecture Engine)

Status: Lean verified (2026-12-23). A cluster build compiled this file with no
error and no sorry; the #print axioms output, saved next to this file as
Sym2SO3.axioms.txt, lists only propext, Classical.choice and Quot.sound.
Mathlib rev fc4f59e (v4.36.0), toolchain leanprover/lean4:v4.36.0.

This file verifies ONE elementary ingredient of Result R1 (SO_3-fixed vectors in
cuspidal representations of SL_3(F_p); full proof: engine/results/R1.md); it is not R1 itself.
R1 also uses Deligne-Lusztig character values, Clifford theory and Kesten's criterion,
which Mathlib lacks.

Statement in words. Over any commutative ring R, let g = [[a, b], [c, d]] act on
binary quadratic forms A x^2 + B x y + C y^2 by the substitution
(x, y) -> (a x + c y, b x + d y). Its matrix on the coefficient vector (A, B, C) is
  sym2 g = [[a^2, a b, b^2], [2 a c, a d + b c, 2 b d], [c^2, c d, d^2]].
Then
  * `sym2_mul`: sym2 (g h) = sym2 g * sym2 h (a monoid homomorphism on matrices);
  * `disc_sym2`: the discriminant Q(A, B, C) = B^2 - 4 A C satisfies
    Q(sym2 g v) = (det g)^2 Q(v);
  * `sym2_transpose_mul_disc`: (sym2 g)^T J (sym2 g) = (det g)^2 J, where J is the
    Gram matrix of Q;
  * `sym2_det`: det (sym2 g) = (det g)^3;
  * `sym2_SL_mem_SO`: for g in SL_2(R), sym2 g preserves J and has determinant 1,
    i.e. Sym^2 sends SL_2(R) into the special orthogonal group SO(Q)(R) of the
    discriminant form. (This is the form b^2 - 4ac used in the readings of R1.)
-/
import Mathlib

namespace ProblemWeb.Sym2SO3

open Matrix

variable {R : Type*} [CommRing R]

/-- The symmetric-square matrix of a 2x2 matrix, acting on coefficient vectors
(A, B, C) of binary quadratic forms A x^2 + B x y + C y^2. -/
def sym2 (g : Matrix (Fin 2) (Fin 2) R) : Matrix (Fin 3) (Fin 3) R :=
  !![g 0 0 ^ 2, g 0 0 * g 0 1, g 0 1 ^ 2;
     2 * g 0 0 * g 1 0, g 0 0 * g 1 1 + g 0 1 * g 1 0, 2 * g 0 1 * g 1 1;
     g 1 0 ^ 2, g 1 0 * g 1 1, g 1 1 ^ 2]

/-- The discriminant form Q(A, B, C) = B^2 - 4 A C. -/
def disc (v : Fin 3 → R) : R := v 1 ^ 2 - 4 * v 0 * v 2

/-- Gram matrix J of the discriminant form: v^T J v = B^2 - 4 A C. -/
def discForm (R : Type*) [CommRing R] : Matrix (Fin 3) (Fin 3) R :=
  !![0, 0, -2; 0, 1, 0; -2, 0, 0]

theorem sym2_mul (g h : Matrix (Fin 2) (Fin 2) R) : sym2 (g * h) = sym2 g * sym2 h := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    (simp [sym2, Matrix.mul_apply, Fin.sum_univ_two, Fin.sum_univ_three,
      -mul_eq_mul_left_iff, -mul_eq_mul_right_iff]; try ring)

theorem disc_sym2 (g : Matrix (Fin 2) (Fin 2) R) (v : Fin 3 → R) :
    disc (sym2 g *ᵥ v) = g.det ^ 2 * disc v := by
  simp only [disc, sym2, Matrix.det_fin_two, Matrix.mulVec, dotProduct, Fin.sum_univ_three]
  simp [-mul_eq_mul_left_iff, -mul_eq_mul_right_iff]
  ring

theorem sym2_transpose_mul_disc (g : Matrix (Fin 2) (Fin 2) R) :
    (sym2 g)ᵀ * discForm R * sym2 g = g.det ^ 2 • discForm R := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    (simp [sym2, discForm, Matrix.mul_apply, Fin.sum_univ_three, Matrix.det_fin_two,
      -mul_eq_mul_left_iff, -mul_eq_mul_right_iff]; try ring)

theorem sym2_det (g : Matrix (Fin 2) (Fin 2) R) : (sym2 g).det = g.det ^ 3 := by
  rw [Matrix.det_fin_three, Matrix.det_fin_two]
  simp [sym2, -mul_eq_mul_left_iff, -mul_eq_mul_right_iff]
  ring

/-- Sym^2 sends SL_2(R) into SO(Q)(R) for the discriminant form Q = B^2 - 4 A C. -/
theorem sym2_SL_mem_SO (g : Matrix.SpecialLinearGroup (Fin 2) R) :
    (sym2 (g : Matrix (Fin 2) (Fin 2) R))ᵀ * discForm R * sym2 (g : Matrix (Fin 2) (Fin 2) R)
      = discForm R ∧ (sym2 (g : Matrix (Fin 2) (Fin 2) R)).det = 1 := by
  refine ⟨?_, ?_⟩
  · rw [sym2_transpose_mul_disc, g.det_coe, one_pow, one_smul]
  · rw [sym2_det, g.det_coe, one_pow]

end ProblemWeb.Sym2SO3

#print axioms ProblemWeb.Sym2SO3.sym2_mul
#print axioms ProblemWeb.Sym2SO3.disc_sym2
#print axioms ProblemWeb.Sym2SO3.sym2_transpose_mul_disc
#print axioms ProblemWeb.Sym2SO3.sym2_det
#print axioms ProblemWeb.Sym2SO3.sym2_SL_mem_SO
