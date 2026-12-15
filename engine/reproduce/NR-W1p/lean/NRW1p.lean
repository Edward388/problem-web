import Mathlib

/-!
# NR-W1p ("lines-planes-solids"): a candidate conjecture of the conjecture engine

For a matroid `M` let `W_i(M)` be the number of flats of rank `i` (Whitney numbers of the second kind).
Log-concavity `W_i ^ 2 ≥ W_(i-1) * W_(i+1)` fails in general (Larson); the smallest known failing index is 73.
The conjecture: it holds at `i = 3` for every matroid of rank at least 5.

Status: open (a conjecture, stated with `sorry`). Definitions are Mathlib's (`Matroid.IsFlat`, `Matroid.eRk`,
`Matroid.eRank`). The non-vacuity check below is proved. Small cases cannot be run with `#eval`/`decide` here (Mathlib's
matroid rank is noncomputable); the numeric small-case checks are the Python scripts of the reproduce folder.
-/

namespace ConjectureEngine.NRW1p

/-- The `i`-th Whitney number of the second kind: the number of flats of `M` of rank `i`. -/
noncomputable def whitney {α : Type*} (M : Matroid α) (i : ℕ) : ℕ∞ :=
  {F : Set α | M.IsFlat F ∧ M.eRk F = i}.encard

/-- Conjecture NR-W1p: every matroid of rank at least 5 on a finite type has `W_2 * W_4 ≤ W_3 ^ 2`. -/
theorem lines_planes_solids {α : Type*} [Finite α] (M : Matroid α) (hM : 5 ≤ M.eRank) :
    whitney M 2 * whitney M 4 ≤ whitney M 3 ^ 2 := by
  sorry

/-- Non-vacuity: the hypothesis is satisfiable (the free matroid on five elements has rank 5). -/
theorem hyp_satisfiable : ∃ M : Matroid (Fin 5), 5 ≤ M.eRank := by
  refine ⟨Matroid.freeOn Set.univ, ?_⟩
  simp

end ConjectureEngine.NRW1p
